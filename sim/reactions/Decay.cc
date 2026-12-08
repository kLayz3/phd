#include "Decay.hh"
#include "G4IonTable.hh"
#include "G4Proton.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include "TGenPhaseSpace.h"
#include <limits>
#include <numeric>

G4ParticleDefinition* particle(const phy::Nucleus& ion) {
	// Use Geant4's built-in proton definition for hydrogen-1.
	if(ion.A == 1 && ion.Z == 1) return G4Proton::Definition();
	
	// Look up or create heavier ions by Z, A, and excitation energy, with zero selecting the ground state.
	auto* def = G4IonTable::GetIonTable()->GetIon(ion.Z, ion.A, 0.);
	if(!def)
		ERROR("Geant4 has no ion with Z={}, A={}", ion.Z, ion.A);

	return def;
}

double Decay::PostStepGetPhysicalInteractionLength(const G4Track& t, double, G4ForceCondition* condition) {
	// Propose a step length and ask Geant4 to invoke the decay only if this process limits the step.
	*condition = NotForced;
	// A parent ID of zero identifies the primary, and DBL_MAX leaves its step unrestricted here.
	if(!event.channel || t.GetParentID() || t.GetVolume()->GetName() != "Target")
		return DBL_MAX;
	// Use the track's current world position and unit direction to project the distance to the chosen depth.
	const double dz = event.requested_z - t.GetPosition().z();
	const double direction = t.GetMomentumDirection().z();
	
	if(direction <= 0)
		return DBL_MAX;
	
	return std::max(0., dz / direction);
}

namespace {
constexpr double width_window = 5.;

double sample_excitation(int id, double excitation, double width, double threshold, double upper) {
	if(width > 0) {
		const double half = width / 2;
		const double low = std::max(threshold, excitation - width_window * width);
		const double high = std::min(upper, excitation + width_window * width);
		if(low >= high) ERROR("Reaction {} has no open decay window", id);
		const double a = atan((low - excitation) / half), b = atan((high - excitation) / half);
		// Transform a uniform Geant4 draw into a Breit–Wigner sample inside the allowed window.
		excitation += half * tan(a + (b - a) * G4UniformRand());
	}
	if(excitation <= threshold || excitation >= upper)
		ERROR("Reaction {} has an excitation outside the allowed decay window", id);
	return excitation;
}

void generate_decay(TGenPhaseSpace& decay, TLorentzVector& mother, size_t count, const double* masses, int id) {
	if(!decay.SetDecay(mother, count, masses)) ERROR("Invalid decay {}", id);
	// Generate uniform Lorentz-invariant phase space (Generate returns a normalized weight).
	while(decay.Generate() < G4UniformRand()) {}
}
} // namespace

G4VParticleChange* Decay::PostStepDoIt(const G4Track& t, const G4Step&) {
	// Start the change record from the projectile's state at the end of the selected step.
	aParticleChange.Initialize(t);
	const auto& channel = *event.channel;
	// Use the rest masses from Geant4's particle definitions for the decay threshold and kinematics.
	const double ground = particle(channel.mother)->GetPDGMass();
	std::vector<double> masses;
	for(const auto& ion: channel.daughters) masses.push_back(particle(ion)->GetPDGMass());
	const auto& intermediate = channel.intermediate;
	const size_t intermediate_count = intermediate ? intermediate->daughter_count : 0;
	const auto prompt_start = masses.begin() + intermediate_count;
	const double prompt_mass = std::accumulate(prompt_start, masses.end(), 0.);
	const double intermediate_threshold = std::accumulate(masses.begin(), prompt_start, 0.);
	double intermediate_ground = 0.;
	double threshold = prompt_mass;
	if(intermediate) {
		intermediate_ground = particle(intermediate->mother)->GetPDGMass();
		// Leave enough mass for the lowest allowed intermediate mass and all prompt daughters.
		threshold += std::max(intermediate_threshold,
			intermediate_ground + intermediate->excitation - width_window * intermediate->width);
	}
	const double ex = sample_excitation(channel.id, channel.excitation, channel.width,
		threshold - ground, std::numeric_limits<double>::infinity());
	// Scale the projectile's current four-momentum by the rest-mass ratio to preserve its velocity.
	const double mass = ground + ex;
	const double mass_ratio = mass / t.GetDynamicParticle()->GetMass();
	const double energy = t.GetTotalEnergy() * mass_ratio;
	const auto p = t.GetMomentum() * mass_ratio;
	event.mother_beta_gamma = p.mag() / mass;
	TLorentzVector mother(p.x(), p.y(), p.z(), energy);
	TGenPhaseSpace decay, intermediate_decay;
	if(intermediate) {
		const double intermediate_ex = sample_excitation(intermediate->id, intermediate->excitation,
			intermediate->width, intermediate_threshold - intermediate_ground,
			mass - prompt_mass - intermediate_ground);
		std::vector<double> first_masses{intermediate_ground + intermediate_ex};
		first_masses.insert(first_masses.end(), prompt_start, masses.end());
		generate_decay(decay, mother, first_masses.size(), first_masses.data(), channel.id);
		TLorentzVector fragment = *decay.GetDecay(0);
		generate_decay(intermediate_decay, fragment, intermediate_count, masses.data(), intermediate->id);
	} else {
		generate_decay(decay, mother, masses.size(), masses.data(), channel.id);
	}
	const auto daughter_momentum = [&](size_t i) -> const TLorentzVector& {
		if(!intermediate) return *decay.GetDecay(i);
		if(i < intermediate_count) return *intermediate_decay.GetDecay(i);
		return *decay.GetDecay(i - intermediate_count + 1);
	};
	std::vector<mnd::geom::Line3D> truth;
	truth.reserve(masses.size());
	// Prepare the change record to receive one secondary track per daughter.
	aParticleChange.SetNumberOfSecondaries(masses.size());
	for(size_t i = 0; i < masses.size(); ++i) {
		const auto& v = daughter_momentum(i);
		auto& line = truth.emplace_back();
		line.p = {0., 0., 0.};
		line.v = {v.Px(), v.Py(), v.Pz()};
		// A dynamic particle combines the daughter's particle definition with its generated lab momentum.
		auto* dp = new G4DynamicParticle(particle(channel.daughters[i]), G4ThreeVector(v.Px(),v.Py(),v.Pz()));
		// Wrap it in a track so Geant4 can transport it from the decay position and time.
		auto* secondary = new G4Track(dp, t.GetGlobalTime(), t.GetPosition());
		// Attach the daughter index to the track so the stepping callback can record its hits.
		secondary->SetUserInformation(new DaughterID(i));
		// Submit the daughter track to the stepping manager via the change record.
		aParticleChange.AddSecondary(secondary);
	}
	event.truth_rho = phy::rho(phy::RhoExpressionType::p, channel.daughters, truth);
	// End the incident track and set its final kinetic energy to zero after replacing it with the daughters.
	aParticleChange.ProposeTrackStatus(fStopAndKill);
	aParticleChange.ProposeEnergy(0.);
	return &aParticleChange;
}
