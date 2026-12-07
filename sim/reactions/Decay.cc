#include "Decay.hh"
#include "G4IonTable.hh"
#include "G4Proton.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include "TGenPhaseSpace.h"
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

G4VParticleChange* Decay::PostStepDoIt(const G4Track& t, const G4Step&) {
	// Start the change record from the projectile's state at the end of the selected step.
	aParticleChange.Initialize(t);
	const auto& channel = *event.channel;
	// Use the rest masses from Geant4's particle definitions for the decay threshold and kinematics.
	const double ground = particle(channel.mother)->GetPDGMass();
	std::vector<double> masses;
	for(const auto& ion: channel.daughters) masses.push_back(particle(ion)->GetPDGMass());
	const double threshold = std::accumulate(masses.begin(), masses.end(), 0.) - ground;
	double ex = channel.excitation;
	if(channel.width > 0) {
		const double half = channel.width / 2;
		const double low = std::max(threshold, ex - 5 * channel.width);
		const double high = ex + 5 * channel.width;
		if(low >= high) ERROR("Reaction {} has no open decay window", channel.id);
		const double a = atan((low-ex)/half), b = atan((high-ex)/half);
		// Transform a uniform Geant4 draw into a Breit–Wigner sample inside the allowed window.
		ex += half * tan(a + (b-a)*G4UniformRand());
	}
	if(ex <= threshold) ERROR("Reaction {} is below threshold", channel.id);
	// Scale the projectile's current four-momentum by the rest-mass ratio to preserve its velocity.
	const double mass = ground + ex;
	const double mass_ratio = mass / t.GetDynamicParticle()->GetMass();
	const double energy = t.GetTotalEnergy() * mass_ratio;
	const auto p = t.GetMomentum() * mass_ratio;
	event.mother_beta_gamma = p.mag() / mass;
	TLorentzVector mother(p.x(), p.y(), p.z(), energy);
	TGenPhaseSpace decay;
	if(!decay.SetDecay(mother, masses.size(), masses.data())) ERROR("Invalid decay {}", channel.id);
	// Generate uniform Lorentz-invariant phase space (Generate returns a normalized weight).
	while(decay.Generate() < G4UniformRand()) {}
	std::vector<mnd::geom::Line3D> truth;
	truth.reserve(masses.size());
	// Prepare the change record to receive one secondary track per daughter.
	aParticleChange.SetNumberOfSecondaries(masses.size());
	for(size_t i = 0; i < masses.size(); ++i) {
		const auto& v = *decay.GetDecay(i);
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
