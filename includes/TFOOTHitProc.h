#pragma once

#include "monad/monad.hxx"
#include "Eigen.h"

#include "TFOOTMapCont.h"
#include "TFOOTCalCont.h"
#include "TFOOTHitCont.h"
#include <boost/preprocessor/repetition/enum.hpp>
#include <boost/preprocessor/tuple/elem.hpp>
#include <cmath>
#include <limits>
#include <numeric>

#include "util/FTrack.h"
#include "util/Geometry.h"
#include "util/DirectedAGraph.hxx"
#include "util/Verbosity.hxx"
#include "util/Option.hxx"

#define GEN_ARG_TYPE_FOOT(z, n, data) \
	BOOST_PP_TUPLE_ELEM(2, 0, data) TFOOTCalCont BOOST_PP_TUPLE_ELEM(2, 1, data)

/* Container to keep track of the cost that the track candidate acquires over the
 * CKF algorithm. Real value only comes from the sum, but keeping individual components
 * checked is used to e.g. normalize different coefficients... */
struct TrackCost {
	static constexpr double DEFAULT_COST_R = 100.0; // default cost per mm^2 difference
	static constexpr double DEFAULT_COST_Q =  12.0; // default cost per charge^2 difference (TODO: not sure)
	static constexpr double DEFAULT_COST_T =   6.0; // default cost per mm^2 of upstream @target difference
	/* For 12C the average sqrt(kq) cost is ~0.3 or so, so variance is ~0.1 or so.
	 * sqrt(kr) is anything between 1-5mm (worst case, probably I messed up alignment. 
	 * Should be ~1mm on a good day. */

	// For k==3 degrees of freedom: total Chi^2 of about 12 is 99% confidence.
	// In ideal world... but both `kt` and `kq` can dance like crazy. */
	static constexpr double DEFAULT_MAX_CANDIDATE_COST = 500;
	static constexpr double DEFAULT_MAX_FINAL_COST = 10;

	static constexpr double NIL_VALUE = NAN;
	
	enum F { KR, KQ, KT };

	static double Cr;
	static double Cq;
	static double Ct;
	static double max_cost;
	static double max_cost_final_track;

	/* Exposing setters and getters because the sideffect is bookkeeping
	 * the sum on the fly, which raw reference accesses would invalidate :-) */
	inline double kr() const noexcept { return kr_; }
	inline double kq() const noexcept { return kq_; }
	inline double kt() const noexcept { return kt_; }

	/* Set the value of individual cost component, and update the total sum.
	 * Handles NAN's and is idempotent. */
	template<enum F o>
	void set(double v) noexcept {
		if(sum_.is_none()) sum_ = mnd::Some{0.0};

		if constexpr(o == KR) {
			if(std::isfinite(kr_)) *sum_ -= kr_;
			kr_ = v;
		}
		if constexpr(o == KQ) {
			if(std::isfinite(kq_)) *sum_ -= kq_;
			kq_ = v;
		}
		if constexpr(o == KT) {
			if(std::isfinite(kt_)) *sum_ -= kt_;
			kt_ = v;
		}
		
		if(std::isfinite(v))
			*sum_ += v;
	}
	template<enum F o>
	bool is_set() const noexcept {
		if constexpr(o == KR) {
			return std::isfinite(kr_);
		}
		else if constexpr(o == KQ) {
			return std::isfinite(kq_);
		}
		else if constexpr(o == KT) {
			return std::isfinite(kt_);
		}
	}

	inline double sum() const noexcept {
		return sum_.value_or(std::numeric_limits<double>::infinity());
	}
	inline void reset() noexcept {
        kr_ = kq_ = kt_ = NAN;
        sum_.reset();
    }

	friend bool operator>(const TrackCost& , double );

	TrackCost() = delete;
	TrackCost(u32 n) : test_track_size(n) {};
	
	u32 test_track_size;

private:
	double kr_ = NAN, kq_ = NAN,  kt_ = NAN;
	mnd::Option<double> sum_ {};
};

struct SkipLayers { u32 value; };

struct TFOOTHitProc : TProcessor <
	TFOOTHitCont
	( BOOST_PP_ENUM(N_FOOT_DETECTORS, GEN_ARG_TYPE_FOOT, (,) ) )
> {
	using Base = TProcessor<TFOOTHitCont( BOOST_PP_ENUM(N_FOOT_DETECTORS, GEN_ARG_TYPE_FOOT, (,) ) )>;
	static constexpr u32 N_PAIRS = TFOOTHitCont::N_PAIRS;

	using FHitMatrix = HitMatrix<RNFOOTPair>;
	using FTrackOnline = Track<N_PAIRS, RNFOOTPair>;

	inline static constexpr float CLUSTER_SIZE_ONE_Q_CUTOFF = 3.0; // when cluster size == 1 doesn't make sense anymore.

	/* Convention. In Kalman coordinates, place target's FOOT-facing edge (downstream edge) nominally at 0.0.
	 * Will be shifted back to "real" FRS coordinates later. */
	inline static constexpr double TARGET_Z = TFOOTHitCont::TARGET_Z;

	inline static constexpr u32 MAX_CANDIDATES = 16; // To how many paths can a node branch to (at most)
	using DAG = DirectedAGraph<u16, N_PAIRS>;

	TFOOTHitProc(TFOOTHitCont& , BOOST_PP_ENUM(N_FOOT_DETECTORS, GEN_ARG_TYPE_FOOT, (const,&) ),
		double = TrackCost::DEFAULT_MAX_CANDIDATE_COST,
		double = TrackCost::DEFAULT_MAX_FINAL_COST,
		const std::array<double,3>& = {NAN, NAN, NAN}, // cost coefficients: {Cr, Cq, Ct}
		bool = false,                                  // requires_valid_upstream_track
		SkipLayers = SkipLayers{0},                    // start the tracking from layer N,
		bool = false,                                  // share first layer; mitigate 'track merging'
		Verbosity = Verbosity::SILENT);
	TFOOTHitProc() = default;
	
	static bool requires_valid_upstream_track;
	static SkipLayers nskip;
	static bool share_first_layer;
	static Verbosity v;

	using PredictionQ = FLayerInfo::PredictionQ;
	using PredictionP = FLayerInfo::PredictionP;
	using PredictionT = mnd::geom::Point2D;
	using Prediction  = FLayerInfo::Prediction; // { PredictionP, PredictionQ }

	/* These next method is slow-ish, especially the space variable predictors.
	 * Based on the current online track, make a prediction on the layer n. */
	Prediction get_prediction(const FTrack& , u32 ) const noexcept;
	
	// Add an entry to the online track, and extrapolate backwards (upstream) to nominal target centre.
	// Then remove the entry and restore the state of the online track as it was before the call.
	// We take by mutable reference, even tho the call 'promises' to return the state as it was before.
	mnd::geom::Point2D extrapolate_to_target_with_update(
		FTrackOnline& , const FHitMatrix::Entry& , u32 ) const noexcept;

	double kr(const FLayerInfo::PredictionP& , const FHitMatrix::Entry& , u32 ) const noexcept;
	double kq(const FLayerInfo::PredictionQ& , const FHitMatrix::Entry& , u32 ) const noexcept;
	double kt(FTrackOnline& ,                  const FHitMatrix::Entry& , u32 ) const noexcept;

	void ProcessEntry() noexcept;

    using CostIndex =  std::pair<double, DAG::Index>;
	using CandidatesBuffer = std::array<CostIndex, 50>;

	void ProcessPair(const std::pair<const TFOOTCalCont&, const TFOOTCalCont&>& , i32 ) noexcept;

	void ConstructDAG() noexcept;
	void AnalyseDAG() noexcept;
	void PreProcess() noexcept;
	void PostProcess() noexcept;
	
	void ValidateParameters();
	void AssignParameters();

#ifdef MND_FOOTTRACK_DEBUG
	void ReplayCostCalculation(const DAG::DAGPath& ) noexcept;
	mnd::Maybe<FHitMatrix::RawHitPairRef> GetHitFromPath(size_t, const DAG::DAGPath& ) const;
#endif

	/* Extrapolation of the upstream track, coming from the FRS TPC's onto the nominal centre
	 * of the 9Be target. */
	mnd::geom::Point2D upstream_hit_loc;
	std::vector<mnd::geom::Line3D> lines;

	DAG dag;
	std::array<FHitMatrix, N_PAIRS> hm; // hit matrices
	
	void SetPairConversionMatrices(int , const FOOTParam& , const FOOTParam& );
	void SetFitConversionMatrices();

	CandidatesBuffer path_specific_candidates_buf;

	FTrackOnline GetPrelimTrackFromPath(const DAG::DAGPath& ) const noexcept;
	void PoisonEntriesFromHMs(const DAG::DAGPath& ) noexcept;
};

STrackingGeometry stg_from_tg(const TrackingGeometry<RNFOOTHit::N_PAIRS>& );
