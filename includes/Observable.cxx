#include "Observable.h"
#include "TRandom3.h"

#include <atomic>
#include <chrono>

namespace {

UInt_t next_seed() noexcept {
	using Clock = std::chrono::system_clock;
	static std::atomic<UInt_t> next{static_cast<UInt_t>(Clock::now().time_since_epoch().count())};
	const auto seed = next.fetch_add(1, std::memory_order_relaxed);
	// ROOT gives seed zero a special meaning.
	return seed == 0 ? next.fetch_add(1, std::memory_order_relaxed) : seed;
}

} // namespace

double mnd::Observable::sample() const {
	if(!std::isfinite(mean))
		return NAN;

	static thread_local TRandom3 random{next_seed()};
	switch(sampling) {
		case SamplingDistribution::Normal:
			return std::isfinite(width) && width >= 0 ? random.Gaus(mean, width) : NAN;
		case SamplingDistribution::Uniform:
			return std::isfinite(width) && width >= 0 ? random.Uniform(mean - width, mean + width) : NAN;
		case SamplingDistribution::Poisson:
			return mean >= 0 ? random.PoissonD(mean) : NAN;
		case SamplingDistribution::Exponential:
			return mean > 0 ? random.Exp(mean) : NAN;
		case SamplingDistribution::Delta:
			return mean;
	}
	return NAN;
}

ClassImp(mnd::Observable);
