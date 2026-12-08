#include "Analysis.hh"
#include "Config.hh"
#include "ExperimentAssumptions.hh"
#include "Observable.h"
#include <filesystem>
#include "Telescope.hh"
#include "monad/monad.hxx"
#include "util/CLI.h"
#include "util/JSONParser.h"
#include "G4Box.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4GenericIon.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4ProcessManager.hh"
#include "G4RunManager.hh"
#include "G4UserEventAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"
#include "TRandom.h"
#include "TROOT.h"
#include <limits>
#include <locale>
#include <set>

using namespace indicators;

namespace {
class EventCountPunctuation final : public std::numpunct<char> {
	char do_thousands_sep() const override { return '\''; }
	std::string do_grouping() const override { return "\3"; }
};

phy::Nucleus parse_ion(const std::string& name) {
	auto n = phy::Nucleus::get_ion(name, true, "reaction list");
	if(!n.valid() || n.A < n.Z || n.Q() != n.Z) ERROR("Expected fully stripped ion: {}", name);
	return n;
}

Resonance read_reaction(const nlohmann::json& spec, int id) {
	Resonance r{id, parse_ion(spec.at("mother")), {}, spec.at("excitation").get<double>() * keV,
		spec.at("width").get<double>() * keV, 0.};
	if(!mnd::is_non_negative(r.excitation, r.width)) ERROR("Invalid resonance energy or width in {}", id);
	unsigned a = 0, z = 0;
	for(const auto& name: spec.at("daughters")) {
		const auto ion = parse_ion(name);
		a += ion.A;
		z += ion.Z;
		r.daughters.push_back(ion);
	}
	if(a != r.mother.A || z != r.mother.Z || r.daughters.size() < 2 || r.daughters.size() > 18)
		ERROR("Invalid daughter list for {}", id);
	std::stable_sort(r.daughters.begin(), r.daughters.end(), [](const auto& lhs, const auto& rhs) {
		return lhs.A > rhs.A;
	});
	if(!std::all_of(r.daughters.begin() + 1, r.daughters.end(), [](const auto& n) { return n.A == 1 && n.Z == 1; }))
		ERROR("Expected a fragment and emitted protons in {}", id);
	return r;
}

std::vector<Resonance> channels(const nlohmann::json& list, const std::vector<int>& ids,
	const std::vector<double>& probabilities) {
	if(ids.size() != probabilities.size()) ERROR("Supply one probability for each reaction ID");
	std::set<int> seen;
	double total = 0;
	std::vector<Resonance> result;
	for(size_t i = 0; i < ids.size(); ++i) {
		const int id = ids[i];
		const auto key = std::to_string(id);
		if(id <= 0 || !list.contains(key) || !seen.insert(id).second)
			ERROR("Unknown or repeated reaction ID {}", id);
		const double p = probabilities[i];
		if(!mnd::is_non_negative(p) || (total += p) > 1.) ERROR("Invalid reaction probabilities (sum must be <= 1)");
		const auto& spec = list.at(key);
		auto r = read_reaction(spec, id);
		r.cumulative_probability = total;
		if(const auto intermediate = spec.find("intermediate"); intermediate != spec.end()) {
			const auto& reference = intermediate->at("reaction");
			if(!reference.is_number_integer() || reference < 1 || reference > std::numeric_limits<int>::max())
				ERROR("Reaction {} needs a positive integer intermediate reaction ID", id);
			const int next_id = reference.get<int>();
			const auto next = list.find(std::to_string(next_id));
			if(next_id == id || next == list.end())
				ERROR("Reaction {} references invalid intermediate reaction {}", id, next_id);
			if(next->contains("intermediate"))
				ERROR("Reaction {} supports one intermediate decay, but reaction {} has its own", id, next_id);
			auto stage = read_reaction(*next, next_id);
			const auto& fragment = r.daughters.front();
			if(stage.mother.A != fragment.A || stage.mother.Z != fragment.Z)
				ERROR("Intermediate reaction {} must decay the fragment {} from reaction {}",
					next_id, fragment.to_string(), id);
			r.intermediate = Resonance::IntermediateDecay{
				next_id, stage.mother, stage.daughters.size(), stage.excitation, stage.width
			};
			stage.daughters.insert(stage.daughters.end(), r.daughters.begin() + 1, r.daughters.end());
			r.daughters = std::move(stage.daughters);
		}
		result.push_back(std::move(r));
	}
	return result;
}

struct BeamProfile {
	phy::Nucleus ion;
	mnd::Observable energy, x, y;
};

class Geometry final : public G4VUserDetectorConstruction {
	const transport::Config& telescope;
public:
	const double downstream_z, thickness;
	Geometry(const transport::Config& t, const nlohmann::json& target) : telescope(t),
		downstream_z(target.at("dz").get<double>() * mm),
		thickness(target.at("thickness").get<double>() * g/cm2 / (mnd::assume::s2::target_density*g/cm3)) {
		if(!mnd::is_positive(thickness) || !mnd::isfinite(downstream_z))
			ERROR("Invalid Be target thickness or placement.");
	}

	// During initialization Geant4 calls Construct() and takes the returned placement as the world.
	G4VPhysicalVolume* Construct() override {
		// The Geant4 material database supplies the standard near-vacuum for the world.
		auto* nist = G4NistManager::Instance();
		auto* vacuum = nist->FindOrBuildMaterial("G4_Galactic");
		const double extent_z = std::max(std::abs(downstream_z - thickness),
			std::abs(downstream_z + telescope.planes.back().z_mm * mm));
		// G4Box takes half-lengths, and G4LogicalVolume binds its shape to a material.
		auto* world = new G4LogicalVolume(new G4Box("World", cfg::worldHalfXY, cfg::worldHalfXY,
			extent_z + 100*mm), vacuum, "World");
		// A placement gives the volume its position and rotation, with a null mother for the world.
		auto* pv = new G4PVPlacement(nullptr, {}, world, "World", nullptr, false, 0, true);
		// Reuse the database's Be composition with the experiment's configured density.
		auto* be = nist->BuildMaterialWithNewDensity("ReactionBe", "G4_Be", (mnd::assume::s2::target_density*g/cm3));
		// The Be slab spans the full transverse simulation volume.
		auto* target = new G4LogicalVolume(
			new G4Box("Target", cfg::worldHalfXY, cfg::worldHalfXY, thickness/2), be, "Target");
		// Place the slab by its centre to fix the downstream face, and enable the overlap check.
		new G4PVPlacement(nullptr, {0, 0, downstream_z - thickness/2}, target, "Target", world, false, 0, true);
		transport::place_telescope(telescope, world, std::nullopt, -downstream_z/mm, false);
		return pv;
	}
};

class Physics final : public G4VModularPhysicsList {
	ReactionEvent& event;
public:
	explicit Physics(ReactionEvent& e) : event(e) {
		// Register the Option 4 electromagnetic models for energy loss and scattering with verbosity 0.
		RegisterPhysics(new G4EmStandardPhysics_option4(0));
		// Specify the default range used to derive material-dependent secondary production thresholds.
		SetDefaultCutValue(cfg::defaultProductionCut);
	}
	void ConstructProcess() override {
		// Install transportation and the registered electromagnetic processes before adding our own.
		G4VModularPhysicsList::ConstructProcess();
		// The generic ion's process manager supplies the custom decay to the dynamically created ions.
		G4GenericIon::Definition()->GetProcessManager()->AddDiscreteProcess(new Decay(event));
	}
	void SetCuts() override {
		// Apply the default production ranges, then raise the electron range to suppress short-range delta rays.
		SetCutsWithDefault();
		SetCutValue(cfg::deltaElectronRangeCut, "e-");
	}
};

class Beam final : public G4VUserPrimaryGeneratorAction {
	G4ParticleGun gun{1}; // One primary ion per event.
	const BeamProfile& profile;
	const std::vector<Resonance>& choices;
	ReactionEvent& event;
	const double downstream_z, thickness;
public:
	Beam(const BeamProfile& p, const std::vector<Resonance>& c, ReactionEvent& e, const Geometry& target)
		: profile(p), choices(c), event(e), downstream_z(target.downstream_z), thickness(target.thickness) {
		// Set the momentum direction once so every primary starts along the beam axis.
		gun.SetParticleMomentumDirection({0, 0, 1});
	}
	// Geant4 calls this once per event to populate its primary vertices before tracking.
	void GeneratePrimaries(G4Event* ge) override {
		event = {};
		// Use a uniform draw from Geant4's random engine to select the reaction channel.
		const double draw = G4UniformRand();
		for(const auto& r: choices) {
			if(draw >= r.cumulative_probability) continue;
			event.channel = &r;
			// A second independent draw samples the reaction depth uniformly across the target.
			event.requested_z = downstream_z - thickness * G4UniformRand();
			event.measurements.resize(r.daughters.size());
			for(auto& track: event.measurements) track.fill(NAN);
			break;
		}
		const double x = profile.x.sample(), y = profile.y.sample();
		const double energy = profile.energy.sample()
			+ mnd::assume::s2::e_dispersion[1] * (x - profile.x.mean);
		if(!mnd::isfinite(x, y) || !mnd::is_positive(energy))
			ERROR("Invalid sampled beam position or entrance energy.");
		// Place the primary just upstream of the target so it enters through the front face.
		gun.SetParticlePosition({x*mm, y*mm, downstream_z - thickness - cfg::beamStartGap});
		// The gun expects the kinetic energy of the whole ion, so multiply the MeV/u sample by A.
		gun.SetParticleEnergy(energy * profile.ion.A * MeV);
		// Resolve the isotope to a Geant4 particle definition for the gun.
		gun.SetParticleDefinition(particle(profile.ion));
		// Copy the gun's current settings into a primary vertex attached to this event.
		gun.GeneratePrimaryVertex(ge);
	}
};

class Crossings final : public G4UserSteppingAction {
	const transport::Config& geometry;
	ReactionEvent& event;
	const double downstream_z;
public:
	Crossings(const transport::Config& g, ReactionEvent& e, double z)
		: geometry(g), event(e), downstream_z(z) {}
	// Geant4 calls this after each step, with access to the track and both step endpoints.
	void UserSteppingAction(const G4Step* step) override {
		// Read the track's user tag to identify the decay daughters among all transported particles.
		auto* track = step->GetTrack();
		auto* id = dynamic_cast<DaughterID*>(track->GetUserInformation());
		if(!id) return;
		// At the pre-step point, fGeomBoundary marks entry into a volume, so select forward entries into SiliconDown.
		auto* pre = step->GetPreStepPoint();
		if(pre->GetStepStatus() != fGeomBoundary || pre->GetPhysicalVolume()->GetName() != "SiliconDown"
			|| pre->GetMomentumDirection().z() <= 0) return;
		// The placement's copy number identifies the detector even though the volumes share a name.
		const int i = pre->GetPhysicalVolume()->GetCopyNo();
		auto& measurement = event.measurements[id->index][i];
		const auto& plane = geometry.planes[i];
		// Get the entry position in world coordinates and check that it lies on the silicon midplane.
		const auto& pos = pre->GetPosition();
		// Fit in aligned coordinates: the strip offset cancels when converting back to world position.
		if(!std::isfinite(measurement) && std::abs(pos.z() - downstream_z - plane.z_mm*mm) < 1e-6*mm)
			measurement = plane.a*pos.x() + plane.b*pos.y();
	}
};

class EndEvent final : public G4UserEventAction {
	ReactionEvent& event;
	Analysis& analysis;
	const u64 total;
	const u64 update_every;
	
	ProgressBar bar {
		option::BarWidth{55},
		option::Start{"["},
		option::Fill{"="},
		option::Lead{">"},
		option::Remainder{" "},
		option::End{"]"},
		option::PostfixText{fmt::format(std::locale(std::locale::classic(), new EventCountPunctuation),
			"Simulating reactions ({:L})", total)},
		option::ForegroundColor{Color::yellow},
		option::ShowPercentage{true},
		option::ShowElapsedTime{true},
		option::ShowRemainingTime{true},
		option::FontStyles{std::vector{FontStyle::bold}}
	};

public:
	EndEvent(ReactionEvent& e, Analysis& a, u64 count)
		: event(e), analysis(a), total(count), update_every((count + 99) / 100) {}

	// The event ID starts at zero for each run, so reset the progress bar on the first event.
	void BeginOfEventAction(const G4Event* current) override {
		if(current->GetEventID() == 0) bar.set_progress(0);
	}

	// Geant4 calls this after tracking the event, once all daughter crossings have been collected.
	void EndOfEventAction(const G4Event* current) override {
		analysis.record(event);
		mnd::PrintProgress(bar, current->GetEventID(), total, update_every);
	}
};
}

int main(int argc, char* argv[]) {
	CLI::App app{"Prompt decays in the 9Be target and propage the outward daughters out of the target, "
		"simulate the reconstruction in the FOOT telescope (assuming straggling). "
		"Is a direct simulation 'counterpart' to the quick/hit/physics program."};

	std::vector<int> ids;
	std::vector<double> probabilities;
	std::string list_path = REACTION_LIST, setup, experiment_path, covariance_path;
	u32 events = 10000;
	double energy = NAN;

	add_logged_option(app, "-w,--which", ids, "Reaction IDs in the JSON list")
		->delimiter(',')
		->required();
	add_logged_option(app, "-p,--probability", probabilities,
		"Probabilities per incident beam particle")
		->delimiter(',')
		->required();
	add_logged_option(app, "-l,--list", list_path, "Reaction list")
		->check(CLI::ReadPermissions);
	add_logged_option(app, "-f,--setup", setup, "FOOT geometry")
		->check(CLI::ReadPermissions);
	add_logged_option(app, "-e,--energy-per-u", energy,
		"Mean primary energy at the target entrance [MeV/u]. Overrides the experiment profile."
		)->check(CLI::PositiveNumber);
	add_logged_option(app, "--experiment", experiment_path, "Incident beam profile JSON")
		->check(CLI::ReadPermissions);
	add_logged_option(app, "--covariance", covariance_path, "FOOT intrinsic resolution JSON")
		->check(CLI::ReadPermissions);
	add_logged_option(app, "-n,--events", events, "Number of incident particles");

	HistConfig hist_config;
	hist_config.add_options(app);

	bool test = false;
	add_logged_flag(app, "--test", test, "Test the CLI. Once parsed, just exit the program.");

	CLI11_PARSE(app, argc, argv);
	if(test) return 0;
	
	srand(time(NULL));
	long seed = static_cast<long>(rand());

	const auto list = ParseJSON(list_path);
	const auto list_dir = std::filesystem::path(list_path).parent_path();
	const auto default_dir = std::filesystem::path(REACTION_LIST).parent_path();
	if(setup.empty())
		setup = (list_dir / list.at("target_file").get<std::string>()).string();
	if(experiment_path.empty())
		experiment_path = (list.contains("experiment_file")
			? list_dir / list.at("experiment_file").get<std::string>()
			: default_dir / "../config/experiment.json").string();
	if(covariance_path.empty())
		covariance_path = (list.contains("covariance_file")
			? list_dir / list.at("covariance_file").get<std::string>()
			: default_dir / "../../params/foot_cov.json").string();

	const auto experiment = ParseJSON(experiment_path);
	const auto& spot = experiment.at("profile");
	BeamProfile beam{parse_ion(experiment.at("beam")), experiment.at("energy").get<mnd::Observable>(),
		spot.at("x").get<mnd::Observable>(), spot.at("y").get<mnd::Observable>()};
	if(!std::isnan(energy))
		beam.energy.mean = energy;
	if(!mnd::is_positive(beam.energy.mean) || !mnd::isfinite(beam.x.mean, beam.y.mean))
		ERROR("Expected finite beam position means and positive mean entrance energy.");

	const auto choices = channels(list.at("reaction"), ids, probabilities);
	const auto telescope = transport::load_config(setup, beam.ion.to_string());

	ReactionEvent event {};
	gROOT->SetBatch(true);
	// Seed Geant4's random engine for transport and the sampling calls that use it.
	G4Random::setTheSeed(seed);
	gRandom->SetSeed(seed);
	
	// The sequential run manager drives one event at a time and owns the registered objects.
	auto manager = std::make_unique<G4RunManager>();
	auto* geometry = new Geometry(telescope, ParseJSON(setup).at("box").at("target"));
	// Register the geometry builder for the initialization phase.
	manager->SetUserInitialization(geometry);
	Analysis analysis(telescope, hist_config, choices, ParseJSON(covariance_path),
		{beam.ion, beam.energy.mean, beam.x.mean, geometry->thickness/mm});
	
	show_console_cursor(false);
	// Register the physics list for process setup, then install the primary, step, and event callbacks.
	manager->SetUserInitialization(new Physics(event));
	manager->SetUserAction(new Beam(beam, choices, event, *geometry));
	manager->SetUserAction(new Crossings(telescope, event, geometry->downstream_z));
	manager->SetUserAction(new EndEvent(event, analysis, events));
	// Build the world and prepare the physics before accepting events.
	manager->Initialize();
	// Run the requested number of incident ions synchronously.
	manager->BeamOn(events);
	
	show_console_cursor(true);
	analysis.write();
}
