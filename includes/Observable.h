#pragma once

#include "util/json_struct_def.hh"
#include "Rtypes.h"

#include <cmath>

namespace mnd {

enum class SamplingDistribution {
	Normal      = 0,
	Uniform     = 1,
	Poisson     = 2,
	Exponential = 3,
	Delta       = 4,
};

constexpr auto format_as(SamplingDistribution distribution) noexcept {
	return fmt::underlying(distribution);
}

struct Observable {
	GET_HELP_AUX_IMPL

	ADD_SERIALIZABLE_FIELD(double, mean,  NAN, 0);
	ADD_SERIALIZABLE_FIELD(double, width, NAN, 1);
	ADD_SERIALIZABLE_FIELD(SamplingDistribution, sampling, SamplingDistribution::Normal, 2);

	/* Each thread has its own RNG, seeded on first use and shared by its Observables.
	 * width is σ for Normal and half-width for Uniform. The other distributions use only mean.
	 * Invalid parameters yield NAN. */
	double sample() const;

	Observable() = default;
	virtual ~Observable() = default;
	ClassDef(Observable, 1);
};

} // namespace mnd

ADD_JSON_TYPE_RESOLUTION(mnd::Observable, 2);
