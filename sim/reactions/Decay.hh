#pragma once

#include "TransportConfig.hh"
#include "util/MPhysics.h"

#include "G4VDiscreteProcess.hh"
#include "G4VUserTrackInformation.hh"
#include <array>
#include <optional>

struct Resonance {
	struct IntermediateDecay {
		int id;
		phy::Nucleus mother;
		size_t daughter_count;
		double excitation, width;
	};

	int id;
	phy::Nucleus mother;
	std::vector<phy::Nucleus> daughters;

	double excitation, width, cumulative_probability;
	// The intermediate's products occupy the first daughter_count slots in daughters.
	std::optional<IntermediateDecay> intermediate {};
};

// Geant4 owns this tag once attached to a track and frees it with the track.
struct DaughterID final : G4VUserTrackInformation {
	explicit DaughterID(size_t i) : index(i) {}
	size_t index;
};

// Each daughter has one entry per detector index in ReactionEvent::measurements.
// The value is the unsmeared midplane position projected onto the plane's
// readout axis (a*x + b*y in world coordinates, in mm), or NaN if no crossing was recorded.
using Measurements = std::array<double, transport::N>;

struct ReactionEvent {
	const Resonance* channel = nullptr;
	double requested_z = NAN;
	double mother_beta_gamma = NAN;
	double truth_rho = NAN;
	std::vector<Measurements> measurements;
};

G4ParticleDefinition* particle(const phy::Nucleus& ion);

class Decay final : public G4VDiscreteProcess {
	ReactionEvent& event;

public:
	explicit Decay(ReactionEvent& e) : G4VDiscreteProcess("PromptDecay"), event(e) {}
	double PostStepGetPhysicalInteractionLength(const G4Track&, double, G4ForceCondition*) override;
	G4VParticleChange* PostStepDoIt(const G4Track&, const G4Step&) override;
	// The required mean-free-path hook is unused because the step proposal above uses a sampled depth.
	double GetMeanFreePath(const G4Track&, double, G4ForceCondition*) override { return DBL_MAX; }
};
