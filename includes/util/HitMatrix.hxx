#pragma once

#include "Eigen.h"
#include "monad/monad.hxx"

#include <cmath>
#include <type_traits>

#ifndef MND_HITMATRIX_DO_BOUNDS_CHECK
//#	define MND_HITMATRIX_DO_BOUNDS_CHECK
#endif

template<typename> struct HitMatrix;

namespace mnd { namespace hm {

struct Q {
	// Float chosen to have Data nicely aligned. Also precision isn't needed
	using underlying_type = f32;
	underlying_type qx, qy;

	inline double mean() const noexcept { return 0.5*(qx+qy); }
	inline double var() const noexcept {
		double d = qx-qy;
		return 0.5*d*d;
	}
	inline double s() const noexcept { return std::sqrt( var() ); }

	inline bool HasValue() const noexcept { return std::isfinite(qx); }
	inline explicit operator bool() const noexcept { return HasValue(); }

};
static_assert(sizeof(Q) == 2*sizeof(f32));

/* Data cannot be packed as just (pos,q) into std::optional, as also
 * the third state is required. So the type is extended a'la optional,
 * but with the third state present. Furthermore, std::optional<Data> would be padded to 64-byte wide. */
struct Data {
	using q_type = Q;
	using xy_type = Eigen::Vector2d;
	// Keep it general, since maybe in the future we move to long double
	using xy_underlying_type = xy_type::Scalar; // double

	static constexpr size_t X_TAG = 0;
	static constexpr size_t Y_TAG = 1;
	// The cache is indexed as (x,y): a row shares x and a column shares y.

	enum State : u32 {
		UNEVALUATED      = 0,
		READY            = 1U << 0,
		POISONED_X_ONCE  = 1U << 1,
		POISONED_X_TWICE = 1U << 2,
		POISONED_Y_ONCE  = 1U << 3,
		POISONED_Y_TWICE = 1U << 4,
		POISONED = POISONED_X_ONCE | POISONED_X_TWICE | POISONED_Y_ONCE | POISONED_Y_TWICE,
	};

	xy_type pos; // 16B
	q_type q;    //  8B
	State state; //  4B

	inline void reset() noexcept { state = UNEVALUATED; }
	inline bool has_value() const noexcept { return static_cast<bool>(state & READY); }
	inline bool is_poisoned() const noexcept {
		return static_cast<bool>(state & POISONED);
	}

	/* If either the x- or the y- direction got poisoned twice, then it is 2.
	 * Else if any of the entries are poisoned, it is 1. Else 0. */
	inline u32 poison_level() const noexcept {
		if(state & (POISONED_X_TWICE | POISONED_Y_TWICE)) return 2;
		return is_poisoned() ? 1 : 0;
	}

	/* Add a poison level to the entry. Namely, the caller must specify if the poisoning comes
	 * along a column, or along a row */
	template<size_t > void do_poison() noexcept = delete;

	inline xy_underlying_type X() const noexcept { return pos(0); }
	inline xy_underlying_type Y() const noexcept { return pos(1); }
};
static_assert(std::is_aggregate_v<Data> && sizeof(Data) == 32);

template<>
inline void Data::do_poison<Data::X_TAG>() noexcept {
	const State flag = (state & POISONED_X_ONCE) ? POISONED_X_TWICE : POISONED_X_ONCE;
	state = static_cast<State>(state | flag);
}
template<>
inline void Data::do_poison<Data::Y_TAG>() noexcept {
	const State flag = (state & POISONED_Y_ONCE) ? POISONED_Y_TWICE : POISONED_Y_ONCE;
	state = static_cast<State>(state | flag);
}

struct Cached {
	template<typename> friend struct ::HitMatrix;
	using Storage = Eigen::Matrix<
		Data,
		Eigen::Dynamic,
		Eigen::Dynamic
	>;

	decltype(auto) operator()(size_t i, size_t j) const noexcept { return ( cache(i,j) ); }
	decltype(auto) operator()(size_t i, size_t j)       noexcept { return ( cache(i,j) ); }

	MND_FORCE_INLINE void resize(size_t nx, size_t ny) noexcept {
		cache.resize(static_cast<Eigen::Index>(nx),
		             static_cast<Eigen::Index>(ny));
	}
	MND_FORCE_INLINE void clear() noexcept {
		for(auto j = 0; j < cache.cols(); ++j)
			for(auto i = 0; i < cache.rows(); ++i) {
				cache(i,j).reset();
			}
	}
	MND_FORCE_INLINE void resize_and_clear(size_t nx, size_t ny) noexcept {
		this->resize(nx, ny);
		this->clear();
	}

private:
	Storage cache;
};
} /* namespace hm */

#define DECL_TYPE_TRAIT_HAS_FIELD(FIELD) \
	template<typename, typename = void> \
	struct has_##FIELD##_field : std::false_type {}; \
	\
	template<typename T> \
	struct has_##FIELD##_field<T, std::void_t<decltype(std::declval<T&>().FIELD)>> \
		: std::true_type {}; \

#define DECL_TYPE_TRAIT_HAS_CONST_METHOD(RETVAL, METHOD) \
	template<typename, typename = void> \
	struct has_const_##METHOD##_##RETVAL##_method : std::false_type {}; \
	\
	template<typename T> \
	struct has_const_##METHOD##_##RETVAL##_method< \
		T, \
		std::void_t<decltype(std::declval<T&>().METHOD())> \
	> : std::is_convertible< \
		decltype(std::declval<const T&>().METHOD()), RETVAL \
	> {};


DECL_TYPE_TRAIT_HAS_FIELD(x)
DECL_TYPE_TRAIT_HAS_FIELD(y)
DECL_TYPE_TRAIT_HAS_FIELD(z)
DECL_TYPE_TRAIT_HAS_FIELD(Q)
DECL_TYPE_TRAIT_HAS_FIELD(q)
DECL_TYPE_TRAIT_HAS_FIELD(m)

DECL_TYPE_TRAIT_HAS_CONST_METHOD(double, GetZx)
DECL_TYPE_TRAIT_HAS_CONST_METHOD(double, GetZy)

} /* namespace mnd */

template<typename FOOTPair>
struct HitMatrix {
private:
	static_assert(mnd::has_x_field<FOOTPair>::value,
		"Underlying type `T` must have `x` field.");
	static_assert(mnd::has_y_field<FOOTPair>::value,
		"Underlying type `T` must have `y` field.");
	static_assert(mnd::has_const_GetZx_double_method<FOOTPair>::value,
		"Underlying type `T` must have double T::GetZx() const method.");
	static_assert(mnd::has_const_GetZy_double_method<FOOTPair>::value,
		"Underlying type `T` must have double T::GetZy() const method.");

	using hit_type_x  = typename mnd::meta::is_indexable_range <
		mnd::remove_cvref_t<decltype( std::declval<FOOTPair&>().x )>
	>::underlying_type;
	using hit_type_y  = typename mnd::meta::is_indexable_range <
		mnd::remove_cvref_t<decltype( std::declval<FOOTPair&>().y )>
	>::underlying_type;

	static_assert(std::is_same<hit_type_x , hit_type_y >::value,
		"FOOTPair::x and FOOTPair::y must contain the same hit type.");
	static_assert(mnd::has_m_field<hit_type_x>::value,
		"hit_type must have field .m");
	static_assert(mnd::has_Q_field<hit_type_x>::value,
		"hit_type must have field .Q");
	
	using q_type_x = std::decay_t<decltype( std::declval<hit_type_x>().Q )>;
	static_assert(mnd::has_q_field<q_type_x>::value,
		"Q_type must have field .q");
	
public:
	using hit_type = hit_type_x;
	using q_type = q_type_x;
	
	using Entry = mnd::hm::Data;
	using Cached  = mnd::hm::Cached;
	using ActiveIndex = uint32_t;
	struct RawHitPairRef { hit_type const *x, *y; };

	static constexpr auto X = Entry::X_TAG;
	static constexpr auto Y = Entry::Y_TAG;
	
	HitMatrix() = default;
	HitMatrix(FOOTPair const& rhs): p(&rhs) {}

	/* Evaluate c(i,j) element. */
	Entry const& operator()(ActiveIndex i, ActiveIndex j) const noexcept {
	#if defined(MND_HITMATRIX_DO_BOUNDS_CHECK)
		if(i >= static_cast<ActiveIndex>(GetN<X>()))
			ERROR("HitMatrix::operator(i,j): Requested x-index {} out of bounds ({})", static_cast<u32>(i), GetN<X>());
		if(j >= static_cast<ActiveIndex>(GetN<Y>()))
			ERROR("HitMatrix::operator(i,j): Requested y-index {} out of bounds ({})", static_cast<u32>(j), GetN<Y>());
	#endif

		auto& slot = cache(i,j);
		if(! slot.has_value() ) {
			const hit_type& hx = p->x[i];
			const hit_type& hy = p->y[j];
			slot = Entry {
				{ hx.m, hy.m },
				{ hx.Q.q, hy.Q.q },
				static_cast<Entry::State>(slot.state | Entry::READY)
			};
		}
		return slot;
	}

	template<size_t L>
	double GetZ() const noexcept {
		if constexpr(L == X)
			return p->GetZx();
		else if constexpr(L == Y)
			return p->GetZy();
		else
			static_assert(L == X || L == Y, "Axis parameter supplied must be 'X' or 'Y' (or 0,1) respectively.");
	}
	
	/* Called at the start of tracking, to initialize the entry. */
	void InitEvent(const FOOTPair& cont ) noexcept {
		p = &cont;
		size_t const nx = p->x.size(), ny = p->y.size();
		cache.resize_and_clear(nx, ny);
	}

	bool is_poisoned(ActiveIndex i, ActiveIndex j) const noexcept {
	#if defined(MND_HITMATRIX_DO_BOUNDS_CHECK)
		if(i >= static_cast<ActiveIndex>(GetN<X>()) or j > static_cast<ActiveIndex>(GetN<Y>())) {
			ERROR("HitMatrix::is_poisoned(): Requested {}-index {}/{} out of bounds ({}/{})",
				"X/Y", i, j, GetN<X>(), GetN<Y>() );
		}
	#endif
		return cache(i,j).is_poisoned();
	}
	u32 poison_level(ActiveIndex i, ActiveIndex j) const noexcept {
	#if defined(MND_HITMATRIX_DO_BOUNDS_CHECK)
		if(i >= static_cast<ActiveIndex>(GetN<X>()) or j > static_cast<ActiveIndex>(GetN<Y>())) {
			ERROR("HitMatrix::poison_level(): Requested {}-index {}/{} out of bounds ({}/{})",
				"X/Y", i, j, GetN<X>(), GetN<Y>() );
		}
	#endif
		return cache(i,j).poison_level();
	}

	/* Flag the entire row `i` and column `j` as 'poisoned'.
	 * It won't get removed from the index redirection table, but will rather just carry the appropriate bitflags. */
	void poison(ActiveIndex i, ActiveIndex j) noexcept {
		const size_t nx = GetN<X>();
		const size_t ny = GetN<Y>();

	#if defined(MND_HITMATRIX_DO_BOUNDS_CHECK)
		if(i >= static_cast<ActiveIndex>(nx) or j >= static_cast<ActiveIndex>(ny)) {
			ERROR("HitMatrix::poison(): Requested {}-index {}/{} out of bounds ({}/{})",
				"X/Y", i, j, nx, ny);
		}
	#endif

		auto col = cache.cache.col(j); // Eigen::ColXpr
		for(size_t i_ = 0; i_ < nx; ++i_)
			col(i_).do_poison<Y>();

		auto row = cache.cache.row(i); // Eigen::RowXpr
		for(size_t j_ = 0; j_< ny; ++j_)
			row(j_).do_poison<X>();
	}
	
	/* Eager function, force the computation of the entire matrix. */
	const Cached& EvalAll() const noexcept {
		const size_t nx = GetN<X>();
		const size_t ny = GetN<Y>();
		cache.resize(nx, ny);

		for(size_t j=0; j<ny; ++j) {
			const hit_type& hy = p->y[j];
			for(size_t i=0; i<nx; ++i) {
				auto& slot = cache(i,j);
				if(slot.has_value()) continue;
				
				const hit_type& hx = p->x[i];

				slot = Entry {
					{ hx.m, hy.m },
					{ hx.Q.q, hy.Q.q },
					static_cast<Entry::State>(slot.state | Entry::READY)
				};
			}
		}
		return cache;
	}

	/* Dimension of the full matrix state along the axes. Invariant relative to the prior `pop` invocations. */
	template<size_t L>
	inline size_t GetN() const noexcept {
		if constexpr(L == X)
			return p->x.size();
		else if constexpr(L == Y)
			return p->y.size();
		else
			static_assert(L == X || L == Y, "Axis parameter supplied must be 'X' or 'Y' (or 0,1) respectively.");
	}

	/* Extract a pointer pair to the requested underlying raw hit.
	 * Does not evaluate and cache the element. Returns always valid pointers for the lifetime. */
	RawHitPairRef GetRaw(ActiveIndex i, ActiveIndex j) const noexcept {
	#if defined(MND_HITMATRIX_DO_BOUNDS_CHECK)
		if(i >= static_cast<ActiveIndex>(GetN<X>()))
			ERROR("HitMatrix::GetRaw(i,j): Requested x-index {} out of bounds ({})", static_cast<u32>(i), GetN<X>());
		if(j >= static_cast<ActiveIndex>(GetN<Y>()))
			ERROR("HitMatrix::GetRaw(i,j): Requested y-index {} out of bounds ({})", static_cast<u32>(j), GetN<Y>());
	#endif
		return { &p->x[i], &p->y[j] };
	}
	
private:
	const FOOTPair* p; /* Reassigned, event-by-event. */
	mutable Cached cache;
	
}; // struct HitMatrix

struct RNFOOTPair;
struct FOOTHit;
// extern template struct HitMatrix<RNFOOTPair>;

template<>
struct fmt::formatter<mnd::hm::Q> : fmt::formatter<double> {
	template<typename Context>
	auto format(const mnd::hm::Q& q, Context& ctx) const {
		auto out = fmt::formatter<double>::format(q.mean(), ctx);
		ctx.advance_to(fmt::format_to(out, "±"));
		return fmt::formatter<double>::format(q.s(), ctx);
	}
};

/* No implementation file. The type is instantiated in the TFOOTHitProc.cxx. */
