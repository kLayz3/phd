#pragma once

/* This TU serves to encapsulate API of "online tracking" for the CKF algorithm.
 * Basically, will encapsulate everything necessary for updating, caching and going back and forth
 * while tranversing the DAGs. */

#include "Eigen/Core"
#include "monad/monad.hxx" // only used for assert+fmt stuff

#include <cmath>
#include <limits>
#include <type_traits>

#include "util/PolyFitter.h"
#include "util/HitMatrix.hxx"
#include "util/Geometry.h"
#include "util/DirectedAGraph.hxx"
#include "util/Option.hxx"
#include "util/Interval.hxx"

#include "../Eigen.h"

namespace mnd {
namespace track {

/* Nullable according to the mu field's special NAN. */
struct Q {
	using value_type = double;

	value_type mu, v;

	inline value_type& mean() noexcept { return mu; }
	inline value_type const& mean() const noexcept { return mu; }
	inline value_type& var() noexcept { return v; }
	inline value_type const& var() const noexcept { return v; }

	inline value_type s() const noexcept { return std::sqrt( var() ); }
};

} // namespace track

namespace detail {

/* Hack for niche-optimized layout of optional type. */
struct TrackQ_ {
	using value_type = track::Q;
	inline constexpr static double nil = none_f64;
	inline constexpr static u64 nil_bits = none_bits_f64;

	constexpr TrackQ_() : val_{nil, 0.0} {}
	constexpr TrackQ_(None_t ) : val_{nil, 0.0} {}
	constexpr TrackQ_(value_type val) : val_(std::move(val)) {}

	inline constexpr bool has_value() const noexcept {
		return __builtin_bit_cast(u64, val_.mu) != nil_bits;
	}
	inline constexpr void reset() noexcept { val_.mu = nil; }

	MND_OPTION_ADD_UNCHECKED_ACCESS

private:
	value_type val_;
};

} // namespace detail

/* Ok: I might've overkilled it. Fuck it. Basically: by parking the `struct { double x,y; };`
 * behind an std::optional<> pads the struct to a 3x64 bits. That's why std::optional is cursed.
 * My own wrapper hacks this by allowing a custom provided underlying 'sum-type' which has to
 * only implement a few constexpr methods and expose a value_type and that's basically it.
 * A simple "glorified" NAN abuser. TBH, it's probably a negligible runtime gain, but is cool AF NGL.
 * TMP is actually so goated ... ／人 ⌒ ‿‿ ⌒ 人＼ */
template<>
class Option<track::Q> : public detail::OptionBase<Option<track::Q>, detail::TrackQ_> {
	using base = detail::OptionBase<Option<track::Q>, detail::TrackQ_>;
public:
	using base::base;
	using base::operator=;
};
static_assert(sizeof(Option<track::Q>) == sizeof(track::Q));

} // namespace mnd

/* A simple type that abstracts away storing some 'base' charge values and returning some kind of a combined charge measurement.
 * Keep it as a higher-order functor for now, to potentially enter some state inside the combinator later on.
 * E.g. that different FOOTs also have some other dependence here... */
template <
	size_t Capacity,
	typename EntryType  = mnd::hm::Q,
	typename ResultType = mnd::track::Q
> struct QCombinator {
	QCombinator& operator+=(const EntryType& e) noexcept {
		/* it's noexcept, since `ERROR(..)` simply calls std::abort */
		if(N == Capacity)
			ERROR("Trying to add an entry but capacity {} already reached.\n", Capacity);
		buffer[N++] = e;
		value.reset();
		return *this;
	}

	const EntryType& operator[](size_t i) const noexcept {
#if defined(MND_HITMATRIX_DO_BOUNDS_CHECK)
		if(i >= N)
			ERROR("Requesting index: {}, but currently combinator ({}) has {} entries (capacity={})",
				i, MND_SELF_TYPE_NAME, N, Capacity);
#endif
		return buffer[i];
	}
	
	double size() const noexcept { return N; }
	
	EntryType* pop_back() noexcept { // no-op for N==0
		if(N == 0) return nullptr;
		
		// Reset statistics result only if we pop a non-null value.
		EntryType* last = &buffer[N-1];
		if(*last) value.reset(); // mnd::hm::Q::operator bool();
		--N;
		return last;
	}

	QCombinator& operator--() { pop_back(); return *this; }

	/* Result accesses are lazily calculated. We could have null values stashed in there.
	 * Don't take them into account when calculating the statistics. */
	const ResultType& get() const noexcept {
		if(value.is_none()) {
			int nvalid = 0;
			double sum = 0;
			for(size_t i=0; i<N; ++i) {
				if(buffer[i]) {
					sum += buffer[i].qx + buffer[i].qy;
					++nvalid;
				}
			}
			if(nvalid == 0) {
				value = mnd::Some{ResultType{NAN, NAN}};
				return *value;
			}

			const double mean = sum / (2*nvalid);
			double M2 = 0;
			
			for(size_t i=0; i<N; ++i) {
				if(buffer[i]) {
					double dx = buffer[i].qx - mean;
					double dy = buffer[i].qy - mean;
					M2 += dx*dx + dy*dy;
				}
			}
			value = mnd::Some {
				ResultType{mean, M2 / (2*nvalid - 1)}
			};
		}
		return *value;
	}

	double mean() const noexcept { return get().mean(); }
	double var() const noexcept { return get().var(); }
	friend struct fmt::formatter<QCombinator>;

private:
	size_t N = 0;
	std::array<EntryType, Capacity> buffer;
	mutable mnd::Option<ResultType> value {}; // lazily evaluated and cached.

}; // struct QCombinator

struct FTrack {
	mnd::geom::Line3D l;
	mnd::track::Q q;
};

namespace mnd {
namespace detail {

/* Hack for niche-optimized layout of optional type. */
struct FTrack_ {
	using value_type = ::FTrack;
	inline constexpr static double nil = none_f64;
	inline constexpr static u64 nil_bits = none_bits_f64;

	constexpr FTrack_() : val_{} {
		val_.q.mu = none_f64;
	}
	constexpr FTrack_(None_t ) : FTrack_() {}
	constexpr FTrack_(value_type val) : val_(std::move(val)) {}

	inline constexpr bool has_value() const noexcept {
		return __builtin_bit_cast(u64, val_.q.mu) != nil_bits;
	}
	inline constexpr void reset() noexcept { val_.q.mu = nil; }
	
	MND_OPTION_ADD_UNCHECKED_ACCESS

private:
	value_type val_;
};
} // namespace detail

template<>
class Option<::FTrack> : public detail::OptionBase<Option<::FTrack>, detail::FTrack_> {
	using base = detail::OptionBase<Option<::FTrack>, detail::FTrack_>;
public:
	using base::base;
	using base::operator=;
};
static_assert(sizeof(Option<::FTrack>) == sizeof(::FTrack));

} // namespace mnd

struct FLayerInfo {
	using Entry = mnd::hm::Data;
	using EntryXYUnderlyingType = Entry::xy_underlying_type; // double | long double

	using PredictionP = Entry::xy_type;
	using PredictionQ = mnd::track::Q::value_type; // float|double|long double

	/* What the (q,(u,v)) of the following layer should be. */
	struct Prediction {
		PredictionP p;
		PredictionQ q;
	};

	/* Conversion matrix from a track vector normal repr: ν = (x0, ax, y0, ay)ᵀ into FOOT pair's measurement (u,v).
	 * Each detector in the pair is rotated by an angle θx,θy and placed at different positions: zu,zv.
	 * A = ( cosθx ,  zu*cosθx , sinθx , zu*sinθx
	 *      -sinθy , -zv*sinθy , cosθy , zv*cosθy ) .
	 * Then:  (u,v)ᵀ = Aν - dxy .
	 * Since this becomes a submatrix of a bigger Nx4 design problem's A matrix, keep these matrices
	 * row major, then the bigger Nx4 can just construct itself (as a row major) trivially from a sequence of references
	 * to these smaller blocks and stack them together as rows. Also transpose(A) never really gets called, so
	 * SIMD likes the RowMajor alignment more. */
	Eigen::Matrix<EntryXYUnderlyingType, 2, 4, Eigen::RowMajor> A; // Cache
	Eigen::Vector<EntryXYUnderlyingType, 2> dxy; // Translation vector calib param; each detector might be translated by dx|dy
	Eigen::Vector<EntryXYUnderlyingType, 2> z;   // Calib param; raw zx,zy of the two detectors in the layer.

	/* This doesn't touch or evaluate any of the underlying mutable cache entries. So it is perfectly const.
	 * Evaluate the ftrack vector normal repr: ν = (x0, ax, y0, ay)ᵀ, and charge combinator's mean from
	 * the sequence (q1,q2,..) into "prediction" for this layers' measurement ((u,v),Q). */
	Prediction prediction(const FTrack& ) const noexcept;
};

/* Since different charges can scatter by different amounts. We keep a sequence of covariance matrices here.
 * Each one of them is key'ed by the range of charge values they accept.
 * This complete instance is parsed by the input parameters.
 * In our case, there are NLayers = 4, so total number is N=8 detectors. The two covariance-matrix is therefore:
 * ∑ = ( Var(m0|m0) , Var(m0|m1) , Var(m0|m2) , Var(m0|m3), Var(m0|m4) , Var(m0|m5) , Var(m0|m6) , Var(m0|m7)
 *       Var(m1|m0) , Var(m1|m1) , Var(m1|m2) , Var(m1|m3), Var(m1|m4) , Var(m1|m5) , Var(m1|m6) , Var(m1|m7)
 *       Var(m2|m0) , Var(m2|m1) , Var(m2|m2) , Var(m2|m3), Var(m2|m4) , Var(m2|m5) , Var(m2|m6) , Var(m2|m7)
 *       Var(m3|m0) , Var(m3|m1) , Var(m3|m2) , Var(m3|m3), Var(m3|m4) , Var(m3|m5) , Var(m3|m6) , Var(m3|m7)
 *       Var(m4|m0) , Var(m4|m1) , Var(m4|m2) , Var(m4|m3), Var(m4|m4) , Var(m4|m5) , Var(m4|m6) , Var(m4|m7)
 *       Var(m5|m0) , Var(m5|m1) , Var(m5|m2) , Var(m5|m3), Var(m5|m4) , Var(m5|m5) , Var(m5|m6) , Var(m5|m7)
 *       Var(m6|m0) , Var(m6|m1) , Var(m6|m2) , Var(m6|m3), Var(m6|m4) , Var(m6|m5) , Var(m6|m6) , Var(m6|m7)
 *       Var(m7|m0) , Var(m7|m1) , Var(m7|m2) , Var(m7|m3), Var(m7|m4) , Var(m7|m5) , Var(m7|m6) , Var(m7|m7) )
 * This is needed for the weighted fit at the end. */
template<typename Scalar, size_t N, int Options = 0>
using CovarianceMatrix = Eigen::Matrix<Scalar, N, N, Options>;

template<size_t N>
struct CovarianceMatrixSequence : mnd::KeyedSequence<
	mnd::Interval<f64>,
	CovarianceMatrix<
		typename FLayerInfo::EntryXYUnderlyingType, 2*N
	>,
	mnd::HasIdentity::No
> {
	using Base = mnd::KeyedSequence<
		mnd::Interval<f64>,
		CovarianceMatrix<
			typename FLayerInfo::EntryXYUnderlyingType, 2*N
		>,
		mnd::HasIdentity::No
	>; // needed for mnd::upcast API
};
// ^^^^ We use inheritance instead of type alias, so it can be forward declared.

/* The sequence of FLayerInfo objects corresponding to subsequent layers, builds up design matrices which are
 * used in the "heaviest" part of the Kalman algorithm.
 * Nice thing is that all these matrices can be mostly calculated up front and looked up at main runtime. */

template<size_t N, size_t K>
struct IndexLookupTable {
	static_assert(K <= N);
	using Scalar = typename FLayerInfo::EntryXYUnderlyingType;
	using Matrix = Eigen::Matrix<
		Scalar, 2*K, 4 // 4 since the track is described by 4 degrees of freedom: (x0,ax,y0,ay)
	>;
	using QR = Eigen::ColPivHouseholderQR<Matrix>;
	using OffsetVector = Eigen::Vector<
		Scalar, 2*K
	>;

	constexpr static size_t n_combinations = ::mnd::combi::n_choose_k(N, K);
	constexpr static auto table = /* size is 2 pow k , table is queried with a bitmask. */
		::mnd::combi::combo_index_table<N, K>;
};

template<
	size_t N, /* Total number of layers in the experiment: in our case: 4 */
	size_t K, /* Currently selected number of layers, at the specific point in the problem, in our case: 3|4. */
	typename Derived
> struct DesignMatrixBase : IndexLookupTable<N,K> {
	using IT = IndexLookupTable<N,K>;

	constexpr decltype(auto) get_from_mask(u32 mask) const noexcept {
		if(mask >= mnd::size(IT::table))
			ERROR("DesignMatrixBase::get_from_mask() : invalid access: {} > {}.", mask, mnd::size(IT::table));
		u32 retval =  IT::table[mask];
		if(retval == mnd::combi::invalid)
			ERROR("DesignMatrixBase::get_from_mask() : invalid combination 0x{:08x} yields index -1.", mask);
		
		return static_cast<const Derived&>(*this).table[retval];
	}
	/* Does not check for any bounds. */
	constexpr decltype(auto) get_from_mask_unchecked(u32 mask) const noexcept {
		return static_cast<const Derived&>(*this).table[IT::table[mask]];
	}
};

template<
	size_t N, /* Total number of layers in the experiment: in our case: 4 */
	size_t K  /* Currently selected number of layers, at the specific point in the problem, in our case: 3|4. */
> struct DesignMatrix : DesignMatrixBase<N,K, DesignMatrix<N,K>> {
	using Self = DesignMatrix<N,K>;
	using Base = DesignMatrixBase<N,K, Self>;

	std::array<
		std::pair<
			typename Base::QR,
			typename Base::OffsetVector
		>, Base::IT::n_combinations
	> table;

	/* Is just called by the main TrackingGeometry::init */
	void init(std::array<FLayerInfo, N> const& );
};

/* This is tricky. For the final fit, the covariance-matrix we choose depends on the
 * charge of the track when it is sampled. E.g., for this specific K layers, it is constructed by stitching-up
 * blocks from the full covariance matrices. Each cov-matrix has its own QR decomposition in this case. */
template<
	size_t N, /* Total number of layers in the experiment: in our case: 4 */
	size_t K  /* Currently selected number of layers, at the specific point in the problem, in our case: 3|4. */
> struct DesignMatrixCov : DesignMatrixBase<N,K, DesignMatrixCov<N,K>> {
	using Self = DesignMatrixCov<N,K>;
	using Base = DesignMatrixBase<N,K, Self>;

	using LowerCholeskyInverse = Eigen::Matrix<
		typename Base::IT::Scalar,
		2*K, 2*K
	>;

	/* Both the Base::QR and LowerCholeskyInverse depend on charge, e.g. have more than 1 entry
	 * which depends on the combination, and depends on charge! */
	using QRLSequence = mnd::KeyedSequence <
		mnd::Interval<f64>,
		std::pair<
			typename Base::QR,
			LowerCholeskyInverse
		>,
		mnd::HasIdentity::No
	>;
	std::array<
		std::pair<
			QRLSequence,
			typename Base::OffsetVector
		>, Base::IT::n_combinations
	> table;
	
	/* Is just called by the main TrackingGeometry::init */
	void init(std::array<FLayerInfo, N> const& , CovarianceMatrixSequence<N> const & );
};

template<size_t N> struct DesignMatrix<N,0> {};
template<size_t N> struct DesignMatrix<N,1> {};
template<size_t N> struct DesignMatrixCov<N,0> {};
template<size_t N> struct DesignMatrixCov<N,1> {};
/* First two specs <0> and <1> not rly used but specialize them anyway, to be thrown away. */

/* Cache all the design matrices, for the experiment specific number of layers `N` */
template<
	size_t N,
	template<size_t, size_t> typename DMatrix
> struct DesignMatrixCache {
	static_assert(N >= 2);
	constexpr static size_t n_layers = N;

private:
	template<size_t... Is>
	static auto tuple_type(std::index_sequence<Is...> ) -> std::tuple<DMatrix<N, Is>...>;

	using Storage = decltype( tuple_type(std::make_index_sequence<N+1>{}) );

	Storage subsets;

public:
	template<size_t K>
	constexpr decltype(auto) get() noexcept {
		static_assert(K >= 2 && K <= N);
		return std::get<K>(subsets);
	}

	template<size_t K>
	constexpr decltype(auto) get() const noexcept {
		static_assert(K >= 2 && K <= N);
		return std::get<K>(subsets);
	}
	constexpr size_t size() const noexcept { return N; }
};

/* Only type really exported to be the static container.
 * _One ring to hold them all._ */
template<size_t NLayers>
struct TrackingGeometry {
	std::array<FLayerInfo, NLayers> layer;

	DesignMatrixCache<NLayers, DesignMatrix> fit;
	DesignMatrixCache<NLayers, DesignMatrixCov> cov_enabled_fit;

	/* Here init must be called after each of the layers have been correctly initialized. */
	void init(const CovarianceMatrixSequence<NLayers>& covariances = {});
};

/* Type encapsulating an 'online' track object to be handed over
 * to the Kalman filter. Is nullable! */
template <
	size_t Capacity,
	typename FOOTPair
> struct Track final {
	using FHitMatrix     = HitMatrix<FOOTPair>;
	using FHitMatrixCont = std::array<FHitMatrix, Capacity>;

	using Entry = typename FHitMatrix::Entry;
	using entry_xy_type = typename Entry::xy_type;
	using entry_q_type  = typename Entry::q_type;
	using hm_key_type = u8;

	using Point2D = mnd::geom::Point2D;
	using Line3D = mnd::geom::Line3D;

	/* These are hard-coded. TODO: add it as a static runtime var instead? */
	static constexpr double SP = 0.100 * 0.100; // [ mm^2 ]
	static constexpr double SQ = 0.500 * 0.500; // [ Q^2 ; [Q] = one charge unit ]

	static constexpr auto BareTrack
		= FTrack {
			.l = Line3D{NAN,NAN, NAN,NAN},
			.q = { .mu = NAN, .v = NAN }
		};

	/* ======================== FIELDS ======================== */
	// Sequence of detector position measurements { (u1,v1), (u2,v2), ..., (uN,vN) }
	std::array<entry_xy_type, Capacity> m;
	
	// Sequence of charge measurements {q1, q2, ... qN}
	QCombinator<Capacity, entry_q_type, mnd::track::Q> q;

	/* Hit-matrices of layers are saved in a lookup container, e.g. std::array<FHitMatrix, N_PAIRS>
	 * Here keep the keys (indices) of the sequence of layer indices that constituted the track.
	 * This also serves to quickly look-up the correct design matrix via a combination hash
	 * that gets involved with the track evaluation. */
	std::array<hm_key_type, Capacity> layer_i;

	/* ======================== METHODS ======================== */
	size_t N() const noexcept { return q.size(); }
	
	/* From the current state of the online track, find which layers it currently contains. */
	u32 LayerMask() const noexcept {
		const size_t n_current = N();
		u32 mask = 0x0;
		for(size_t i=0; i < n_current; ++i) {
			mask |= (u32{1} << layer_i[i]);
		}
		return mask;
	}

	/* If track currently holds 0 or 1 points, fill the undeterminable fit fields with ordinary qnan */
	const FTrack& get(const TrackingGeometry<Capacity>& geom) const noexcept {
		if(t.is_none())
			evaluate_track(geom);
		return *t;
	}

	/* The method to materialize the 'final' track, once the Kalman algorithm has been completed.
	 * This returns a fresh FTrack, not the internal reference! The difference is that the final track takes
	 * into account covariant matrix elements of each of the constituting tracks to give back the most 'probable'
	 * fit of the particle trajectory as the particle exits the target. */
	[[nodiscard]] mnd::Option<FTrack> get_final(const TrackingGeometry<Capacity>& geom) const noexcept {
		using value_type = typename Entry::xy_underlying_type;
		const size_t N = this->N();
		mnd::Option<FTrack> retval = mnd::None;
		
		switch(N) {
			case 0 ... 1: break;
			case 2 ... Capacity: {
				const u32 mask = LayerMask();
			
				mnd::static_for<2, Capacity+1>([&](auto K_) {
					constexpr size_t K = decltype(K_)::value;
					if(K != N) return;
	
					// Fetch the cache first. We write out the explicit type to have clarity.
					const auto& /* const DesignMatrixCov<Capacity, K>& */
						cache = geom.cov_enabled_fit.template get<K>();
					const auto& [by_charge, c] =   /* const std::pair<QRLSequence, OffsetVector>& */
				#ifdef MND_DEBUG_ENABLED           /* QRLSequence == mnd::KeyedSequence< */
						cache.get_from_mask(mask); /*   mnd::Interval<f64>, std::pair<Base::QR, LowerCholeskyInverse>> */
				#else
						cache.get_from_mask_unchecked(mask);
				#endif

					/* Okay, so: I could be a scumbag and get back an identity matrix for a failed query,
					 * but then I'd be caching it anyway. This way we simply default to the non cov-enabled fit
					 * and call it a day. */
					const auto found /* const mnd::Option< std::pair<Base::QR, LowerCholeskyInverse>* > */
						= by_charge.get(q.mean()); /* AKA, returns an optional pointer. */
					if(found.is_none()) {
						retval = mnd::Some{get(geom)};
						return;
					}
					const auto& [qr, linverse] = **found;

					Eigen::Vector<value_type, 2*K> rhs;
					for(size_t i = 0; i < K; ++i) {
						rhs.template segment<2>(2 * i) =
							this->m[i] + c.template segment<2>(2 * i);
					}
					rhs = linverse * rhs;

					const Eigen::Vector<value_type,4> result = qr.solve(rhs);
					
					retval = mnd::Some{ FTrack{
						.l = { result(0), result(1), result(2), result(3) },
						.q = q.get()
					}};
				});
				break;
			}
			default:
				mnd::unreachable();
		}
		return retval;
	}

	void Add(const Entry& entry, u32 layer) noexcept {
		const size_t n_current = N();
	#if defined(MND_HITMATRIX_DO_BOUNDS_CHECK)
		if(n_current >= Capacity)
			ERROR("Adding a point to '{}' object. Capacity {} exceeded", MND_SELF_TYPE_NAME, Capacity);
	#endif
		layer_i[n_current] = static_cast<hm_key_type>(layer);
		m[n_current] = entry.pos;
		q += entry.q; // increments n_current

		t.reset();
	}

	void pop_back() {
		if(N() == 0) return;
		q.pop_back(); // will mutate N();
		t.reset();
	}
	void pop_back(FTrack&& replacement) {
		if(N() == 0) return; // throw away replacement in this case. It cannot be valid either way.
		
		q.pop_back(); // will mutate N();
		t = mnd::Some{std::move(replacement)};
	}

	Point2D extrapolate_to(const TrackingGeometry<Capacity>& geom, double z) const noexcept {
		const FTrack& fit = this->get(geom);
		Point2D val = fit.l.Eval(z);
		return val;
	}

	double GetScore(const TrackingGeometry<Capacity>& geom) const noexcept {
		const size_t n_current = N();
		if(n_current <= 2)
			return std::numeric_limits<double>::infinity();
		
		double sp = 0, sq = 0;
		const FTrack& ftrack = get(geom);
		
		for(size_t i=0; i < n_current; ++i) {
			const auto predicted = /* Prediction = { PredictionP, PredictionQ } */
				geom.layer[ layer_i[i]  ].prediction(ftrack);

			const double dr2 = (predicted.p - m[i]).squaredNorm();
			sp += dr2;

			double dqx = q[i].qx - predicted.q;
			double dqy = q[i].qy - predicted.q;
			
			sq += dqx*dqx + dqy*dqy;
		}
		return (sp / Track::SP + sq / Track::SQ) / (n_current - 2);
	}

private:
	/* Main API: a nullable track can be constructed from the currently samples sequence of points.
	 * This call is "heavy" since it must solve the linear design problem.
	 * The prediction matrix which converts a normal-repr track: (x0,ax,y0,ay) to measurements:
	 * A := ( cosθx_0     ,  zu*cosθx_0     , sinθx_0     , zu*sinθx_0
	 *       -sinθy_0     , -zv*sinθy_0     , cosθy_0     , zv*cosθy_0
	 *        cosθx_1     ,  zu*cosθx_1     , sinθx_1     , zu*sinθx_1
	 *       -sinθy_1     , -zv*sinθy_1     , cosθy_1     , zv*cosθy_1
	 *           ⋮                 ⋮             ⋮                ⋮
	 *        cosθx_(N-1) ,  zu*cosθx_(N-1) , sinθx_(N-1) , zu*sinθx_(N-1)
	 *       -sinθy_(N-1) , -zv*sinθy_(N-1) , cosθy_(N-1) , zv*cosθy_(N-1)
	 *      )
	 * m := ( flatten(m[0])       , flatten(m[1])       , ... flatten(m[N-1])       )
	 * c := ( flatten(hm[0]->dxy) , flatten(hm[1]->dxy) , ... flatten(hm[N-1]->dxy) )
	 *
	 * Then solve for ν = (x0,ax,y0,ay)
	 * (AᵀA)ν = Aᵀ(m + c)
	 * Due to lack of params, a Track<> object itself *cannot* on its own construct its own FTrack, it needs
	 * z/θ parameters which are cached and at runtime looked-up by a specific bitmask key from a DesignMatrixCache. */
	void evaluate_track(const TrackingGeometry<Capacity>& geom) const noexcept {
		using value_type = typename Entry::xy_underlying_type;

		const size_t N = this->N();
		switch(N) {
			case 0:
				t = mnd::Some{BareTrack};
				break;
			case 1:
				t = mnd::Some{BareTrack};
				(*t).q = q.get();
				break;
			case 2 ... Capacity: {
				const u32 mask = LayerMask();
			
				mnd::static_for<2, Capacity + 1>([&](auto K_) {
					constexpr size_t K = decltype(K_)::value;
					if(K != N) return;

					const auto& design_matrix = geom.fit.template get<K>();
					const auto& parameters = /* std::pair<QR, Eigen::Vector> */
				#ifdef MND_DEBUG_ENABLED
					design_matrix.get_from_mask(mask);
				#else
					design_matrix.get_from_mask_unchecked(mask);
				#endif
					const auto& qr = parameters.first;
					const auto& c  = parameters.second;
					
					Eigen::Vector<value_type, 2*K> rhs;
					for(size_t i = 0; i < K; ++i) {
						rhs.template segment<2>(2 * i) =
							m[i] + c.template segment<2>(2 * i);
					}

					const Eigen::Vector<value_type,4> result = qr.solve(rhs);
					
					t = mnd::Some{ FTrack{
						.l = { result(0), result(1), result(2), result(3) },
						.q = q.get()
					}};
				});
				break;
			}
			default:
				mnd::unreachable();
		}
	}

	// Result track. Calculated on demand.
	mutable mnd::Option<FTrack> t;

}; // struct Track

template<>
struct fmt::formatter<mnd::track::Q> : fmt::formatter<double> {
	template<typename Context>
	auto format(const mnd::track::Q& q, Context& ctx) const {
		auto out = fmt::formatter<double>::format(q.mean(), ctx);
		ctx.advance_to(fmt::format_to(out, "±"));
		return fmt::formatter<double>::format(q.s(), ctx);
	}
};

template<size_t Capacity, typename Entry, typename Result>
struct fmt::formatter<QCombinator<Capacity, Entry, Result>> {
	constexpr auto parse(fmt::format_parse_context& ctx) { return ctx.begin(); }

	template<typename Context>
	auto format(const QCombinator<Capacity, Entry, Result>& q, Context& ctx) const {
		return fmt::format_to(ctx.out(), "{} => {}", mnd::as_span(q.buffer.data(), q.N), q.get());
	}
};

template<>
struct fmt::formatter<FTrack> {
	constexpr auto parse(fmt::format_parse_context& ctx) { return ctx.begin(); }

	template<typename Context>
	auto format(const FTrack& track, Context& ctx) const {
		return fmt::format_to(ctx.out(), "L -> {}, Q: {}", track.l, track.q);
	}
};

template<size_t Capacity, typename Pair>
struct fmt::formatter<Track<Capacity, Pair>> {
	constexpr auto parse(fmt::format_parse_context& ctx) { return ctx.begin(); }

	template<typename Context>
	auto format(const Track<Capacity, Pair>& track, Context& ctx) const {
		const size_t n = track.N();
		return fmt::format_to(ctx.out(), "{{| (u,v): {:::.4g}, q: {}, i: {} |}}",
			mnd::as_span(track.m.data(), n), track.q, mnd::as_span(track.layer_i.data(), n));
	}
};

#include "FTrack.txx"
