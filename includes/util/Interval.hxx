#pragma once

#include "util/Option.hxx"
#include "util/TextUtils.h"
#include "util/FromChars.h"
#include "monad/accessories/meta.hxx"
#include "monad/accessories/formatting.hxx"
#include <limits>
#include <utility>
#include <type_traits>
#include <tuple>

namespace mnd {

enum class Bound : i32 { Lo = 0, Hi = 1 };
enum class IntervalOrdering : i32 {
	LessThan   = -1,
	Overlapping = 0,
	BiggerThan  = 1,
};
enum class IntervalType { Open, Closed };

/* The interval is always OPEN, unless specifically designated as Closed
 * AKA: if a value is exactly the edge of the interval,
 * it will be indicated as 'outside' */
template<typename T, enum IntervalType itype = IntervalType::Open>
struct Interval {
	using value_type = T;
	constexpr static IntervalType interval_type = itype;

	struct detail {
		constexpr static std::string_view comp_id = (itype == IntervalType::Open) ? "<": "<=";

		/* Ok, so using ternary here to decide which functor to invoke does not guarantee constexpr/noexcept
		 * propagation. And using it inside the lambda together with if constexpr check, also does not guarantee it.
		 * This way, the other-direction check gets completely compiled-out and it works. This was cool to debug.
		 * Just making a testcase for some Foo type with non-constexpr throwing less operator and
		 * non-throwing constexpr less_than operator. */
		constexpr static auto comp = [] {
			if constexpr(itype == IntervalType::Open) {
				return [](const T& smaller, const T& bigger) constexpr
					noexcept(noexcept(bool(smaller < bigger))) -> bool {
						return smaller < bigger;
				};
			} else {
				return [](const T& smaller, const T& bigger) constexpr
					noexcept(noexcept(bool(smaller <= bigger))) -> bool {
						return smaller <= bigger;
				};
			}
		}();

		constexpr static bool is_noexcept = noexcept( comp(std::declval<const T&>(), std::declval<const T&>()) );
		constexpr static std::string_view pos_infinity[] = { "inf", "∞" };
		constexpr static std::string_view neg_infinity[] = { "-inf", "-∞" };
	};

	mnd::Option<T> lo = mnd::None, hi = mnd::None;

	constexpr decltype(auto) front() &      { return (lo); }
	constexpr decltype(auto) front() const& { return (lo); }
	constexpr decltype(auto) back()  &      { return (hi); }
	constexpr decltype(auto) back()  const& { return (hi); }

	constexpr Interval() noexcept = default;
	constexpr Interval(T lo_, T hi_)
		: lo( mnd::Some{std::move(lo_)} ),
		  hi( mnd::Some{std::move(hi_)} )
	{
		if(!is_fine()) MND_THROW("Values compare in false direction !({} {} {}) is caught.",
			*lo, detail::comp_id, *hi);
	}
	constexpr Interval(const std::array<T,2>& range) : Interval(range[0], range[1]) {}

	constexpr bool is_fine() const noexcept(detail::is_noexcept) {
		if(lo.is_some() && hi.is_some())
			return detail::comp(*lo, *hi);

		return true; // In all other cases, one of them is +- inf and the argument is fine.
	}

	template<enum Bound b>
	void set(T val) {
		if constexpr(b == Bound::Hi) {
			hi = mnd::Some{std::move(val)};
		} else {
			lo = mnd::Some{std::move(val)};
		}
		if(!is_fine()) // both lo and hi must be in a value state, so dereffing them is fine.
			MND_THROW("{}::set<{}> - parsed an invalid interval !({} {} {}).",
				MND_SELF_TYPE_NAME, b == Bound::Lo ? "Lo" : "Hi", *lo, detail::comp_id, *hi);
	}

	static Interval from(std::string_view sv) {
		std::string_view view = mnd::trim(sv);
		try {
			auto pos = mnd::find_balanced_brace(view); // will throw if not on brace
			/* Closing brace must be at view's last character. */
			if(pos != view.size()-1 ) MND_THROW("");
			view = view.substr(1, pos-1);
		} catch(...) { /* Just continue.. */ }

		auto split = mnd::split_view(view, ',');
		if(split.size() != 2)
			MND_THROW("{}::from(std::string_view = '{}'): view which splits into: "
				"{} , which is not sized exactly 2!", mnd::type_name<Interval>(), sv, split);

		/* Also trim each split too. So that e.g. "[ 0.22 , 0.55 ]" parses fine. */
		mnd::mutate(split, [](auto v) { return mnd::trim(v); });

		Interval val;
		bool parsed_lo = false, parsed_hi = false;

		/* Try to see if the values are infinities first. */
		mnd::static_for_each(detail::neg_infinity, [&](auto inf) {
			if(split[0] == inf) val.lo = mnd::None, parsed_lo = true;
		});
		mnd::static_for_each(detail::pos_infinity, [&](auto inf) {
			if(split[1] == inf) val.hi = mnd::None, parsed_hi = true;
		});

		if(!parsed_lo) {
			val.lo = string_to_scalar<T>(split[0]);
			parsed_lo = val.lo.is_some();
		}
		if(!parsed_hi) {
			val.hi = string_to_scalar<T>(split[1]);
			parsed_hi = val.hi.is_some();
		}

		if(!parsed_lo || !parsed_hi)
			MND_THROW("{}::from(std::string_view = '{}'): either low or high value of {} not parsable.",
				mnd::type_name<Interval>(), sv, split);
		if(!val.is_fine())
			MND_THROW("{}::from(std::string_view = '{}'): parsed as invalid interval. Split: {} , value: {}!",
				mnd::type_name<Interval>(), sv, split, val);
		
		return val;
	}

	/* Does not handle NAN's. Handles infinities though. */
	constexpr bool is_inside(const T& query) const noexcept(detail::is_noexcept) {
		const bool over_left_bound   = lo.is_some() ? detail::comp(*lo, query) : true;
		const bool above_right_bound = hi.is_some() ? detail::comp(query, *hi) : true;
		return over_left_bound && above_right_bound;
	}

	/* Check if this interval overlaps another interval, assuming both satisfy `is_fine()`.
	 * Two integral intervals must share a representable integer. Other endpoint types
	 * are compared in their shared order, assumed to be dense. */
	template<typename U, enum IntervalType U0>
	constexpr bool overlaps(const Interval<U,U0>& rhs) const {
		if constexpr(std::is_integral_v<T> && std::is_integral_v<U>) {
			/* For example, (0, 2) contains only 1 and (1, 3) contains only 2.
			 * So cannot just directly compare the lower/upper bounds like for other types that
			 * are representing 'dense' fields. Move open bounds one integer inward before 
			 * intersecting the ranges. */
			const auto included_bounds = [](const auto& range) constexpr {
				using Range = std::decay_t<decltype(range)>;
				using V = typename Range::value_type;
				using Bounds = mnd::Option<std::array<V, 2>>;

				constexpr auto min = std::numeric_limits<V>::lowest();
				constexpr auto max = std::numeric_limits<V>::max();
				const auto lower = range.lo.value_or(min);
				const auto upper = range.hi.value_or(max);
				
				if constexpr(Range::interval_type == IntervalType::Open) {
					if((range.lo.is_some() && lower == max) || (range.hi.is_some() && upper == min))
						return Bounds{};
					if(range.lo.is_some()) lower = static_cast<V>(lower + 1);
					if(range.hi.is_some()) upper = static_cast<V>(upper - 1);
				}
				if(lower > upper) return Bounds{};
				return Bounds{ mnd::Some{std::array<V, 2>{lower, upper}} };
			};
			const auto less_equal = [](auto a, auto b) constexpr {
				if constexpr(std::is_signed_v<decltype(a)> && std::is_unsigned_v<decltype(b)>)
					return a < 0 || static_cast<std::make_unsigned_t<decltype(a)>>(a) <= b;
				else if constexpr(std::is_unsigned_v<decltype(a)> && std::is_signed_v<decltype(b)>)
					return b >= 0 && a <= static_cast<std::make_unsigned_t<decltype(b)>>(b);
				else
					return a <= b;
			};
			const auto lhs_bounds = included_bounds(*this);
			const auto rhs_bounds = included_bounds(rhs);
			
			return lhs_bounds.is_some() && rhs_bounds.is_some()
				&& less_equal((*lhs_bounds)[0], (*rhs_bounds)[1])
				&& less_equal((*rhs_bounds)[0], (*lhs_bounds)[1]);
		} // if constexpr(std::is_integral_v<T> ...
		else {
			const auto bounds_overlap = [](const auto& lower, const auto& upper) constexpr -> bool {
				if(lower.is_none() || upper.is_none()) return true;
				if constexpr(itype == IntervalType::Closed && U0 == IntervalType::Closed)
					return *lower <= *upper;
				else
					return *lower < *upper;
			};
			return bounds_overlap(lo, rhs.hi) && bounds_overlap(rhs.lo, hi);
		}
	}

	template<size_t I> constexpr decltype(auto) get() & noexcept {
		if constexpr(I == 0) return (lo);
		if constexpr(I == 1) return (hi);
	}
	template<size_t I> constexpr decltype(auto) get() const& noexcept {
		if constexpr(I == 0) return (lo);
		if constexpr(I == 1) return (hi);
	}
	template<size_t I> constexpr decltype(auto) get() && noexcept {
		if constexpr(I == 0) return std::move(lo);
		if constexpr(I == 1) return std::move(hi);
	}
	template<size_t I> constexpr decltype(auto) get() const&& noexcept {
		if constexpr(I == 0) return std::move(lo);
		if constexpr(I == 1) return std::move(hi);
	}

	template<typename U = T>
	constexpr auto array() const noexcept
		-> std::enable_if_t<
			std::is_floating_point_v<U> && std::is_same_v<U, T>,
		std::array<T, 2>
	> {
		return {
			lo.value_or(-std::numeric_limits<T>::infinity()),
			hi.value_or( std::numeric_limits<T>::infinity())
		};
	}
};
template<typename T>
Interval(T , T ) -> Interval<T, IntervalType::Open>;
template<typename T>
Interval(std::array<T,2> ) -> Interval<T, IntervalType::Open>;

} // namespace mnd

namespace std {
template<typename T, enum ::mnd::IntervalType IT> struct tuple_size<mnd::Interval<T, IT>> : integral_constant<size_t, 2> {};
template<size_t I, typename T, enum ::mnd::IntervalType IT>
struct tuple_element<I, mnd::Interval<T,IT>> {
	using type = mnd::Option<T>;
};
} // namespace std

template<typename T, enum ::mnd::IntervalType IT>
struct fmt::formatter<mnd::Interval<T, IT>> : fmt::formatter<T> {
	template<typename Context>
	auto format(const mnd::Interval<T, IT>& interval, Context& ctx) const {
		if constexpr(IT == ::mnd::IntervalType::Open) {
			ctx.advance_to(fmt::format_to(ctx.out(), "("));
		} else {
			ctx.advance_to(fmt::format_to(ctx.out(), "["));
		}
		auto out = interval.lo.is_some() ? fmt::formatter<T>::format(*interval.lo, ctx)
			: fmt::format_to(ctx.out(), "-∞");
		
		ctx.advance_to(fmt::format_to(out, ", "));

		out = interval.hi.is_some() ? fmt::formatter<T>::format(*interval.hi, ctx)
			: fmt::format_to(ctx.out(), "∞");
		if constexpr(IT == ::mnd::IntervalType::Open) {
			
			return fmt::format_to(out, ")");
		} else {
			return fmt::format_to(out, "]");
		}
	}
};

namespace mnd {

/* Here we apriori assume that the individual intervals pass the 'is_fine()' predicate. */
template<
	typename T, enum IntervalType TO,
	typename U, enum IntervalType UO
> std::enable_if<
	meta::is_comparable<T, U, std::less<>>::value,
	IntervalOrdering
> constexpr operator<(const Interval<T,TO>& lhs, const Interval<U, UO> rhs) {
	if(lhs.overlaps(rhs))
		return IntervalOrdering::Overlapping;

	const auto& [l_lo, l_hi] = lhs;
	const auto& [r_lo, r_hi] = rhs;

	if(l_hi.is_some() && r_lo.is_some() && *l_hi < *r_lo)
		return IntervalOrdering::LessThan;

	if(r_hi.is_some() && l_lo.is_some() && *r_hi < *l_lo)
		return IntervalOrdering::BiggerThan;
}

/* To keep the older API invariant, we also overload the mnd::IsInside. */
template<typename T, enum IntervalType TO>
constexpr bool IsInside(const T& value, const Interval<T,TO>& bounds) noexcept(
	noexcept( bounds.is_inside(value) )
) {
	return bounds.is_inside(value);
}

namespace meta {
template<typename , typename = void>
struct is_interval : std::false_type {};

template<typename T>
struct is_interval<
	std::array<T,2>, std::enable_if_t<
		mnd::meta::is_comparable<T,T, std::less<>>::value
	>
> : std::true_type {};

template<typename T, enum IntervalType TO>
struct is_interval<mnd::Interval<T, TO>> : std::true_type {};

} // namespace meta

enum class HasIdentity : bool { No = false, Yes = true };

/* No need for std::map|hashmap since the sequence is rather small.
 * A single kv contiguous container is the fastest. */
template<typename , typename , enum HasIdentity >
struct KeyedSequence;

template<
	typename Interval,
	typename ValueType
> struct KeyedSequence<Interval,ValueType, HasIdentity::No> {
	/* The underlying scalar type must be comparable with itself, according to < policy. */
	static_assert(mnd::meta::is_interval<Interval>::value,
		"Interval values (used as 'keys' for the lookup) must be either std::array<T,2> or mnd::Interval<T>.");
	
	using KeyType = typename Interval::value_type;
	using Sequence = std::vector< std::pair<Interval, ValueType> >;
	
	Sequence m;
	
	size_t size() const noexcept { return m.size(); }
	auto begin() const noexcept { return m.begin(); }
	auto end() const noexcept { return m.end(); }
	
	/* The sequences are to be sorted in intervals. Check explicitly here. */
	bool is_ordered() const {
		for(size_t n = 1; n <= size()-2; ++n) {
			if(! (m[n-1].first < m[n].first))
				return false;
		}
	}

	/* Queried by the ::mnd::IsInside() function. Each KeyedSequence key must overload this method. */
	mnd::Option<ValueType const*> get(const KeyType& query) const noexcept {
		for(const auto& [range, val] : m) {
			if(::mnd::IsInside(query, range))
				return mnd::Some{&val};
		}
		return mnd::None;
	}

	template<typename K, typename V>
	void push_back(K&& key, V&& value) {
		m.emplace_back( std::forward<K>(key), std::forward<V>(value) );
	}

	template<typename K, typename... Args>
	typename Sequence::value_type& emplace_back(K&& key, Args&&... args) {
		return m.emplace_back(
			std::piecewise_construct,
			std::forward_as_tuple(std::forward<K>(key)),
			std::forward_as_tuple(std::forward<Args>(args)...)
		);
	}
};

/* We differentiate two sequences, one where the get() method returns an optional pointer,
 * and another one where the get() method returns an identity which is a valid reference. */
template<
	typename Interval,
	typename ValueType
> struct KeyedSequence<Interval, ValueType, HasIdentity::Yes>
	: KeyedSequence<Interval, ValueType, HasIdentity::No>
{
	using Base = KeyedSequence<Interval, ValueType, HasIdentity::No>;
	using KeyType = typename Base::KeyType;
	
	/* So cool: if binding to an auto instead, then it isn't really an NxN identity matrix.
	 * It is actually a lazy expression of the same. Eigen is really cool, holy hell :)
	 * This is also why it cannot be constexpr. Otherwise it won't bind to the ValueType. */
	inline static const ValueType identity = ValueType::Identity();

	const ValueType& get(const KeyType& query) const noexcept {
		for(const auto& [range, val] : Base::m) {
			if(IsInside(query, range))
				return val;
		}
		return identity;
	}
};

} // namespace mnd

template<typename Key, typename Value, mnd::HasIdentity Policy>
struct fmt::range_format_kind< mnd::KeyedSequence<Key, Value, Policy>, char>
	: std::integral_constant<fmt::range_format, fmt::range_format::disabled> {};

template<typename Key, typename Value, mnd::HasIdentity Policy>
struct fmt::formatter<mnd::KeyedSequence<Key, Value, Policy>> {
	using KeySeq = mnd::KeyedSequence<Key, Value, Policy>;

	bool newline_after_key = false;
	fmt::formatter<Value> value_fmt;

	constexpr auto parse(fmt::format_parse_context& ctx) {
		auto it = ctx.begin();
		const auto end = ctx.end();

		if(it != end && *it == 'n') {
			newline_after_key = true;
			++it;
		}
		if(it != end && *it != '}') {
			if(*it != ':') throw fmt::format_error("expected ':' before the value format");
			++it;
		}

		ctx.advance_to(it);
		return value_fmt.parse(ctx);
	}

	template<typename Context>
	auto format(const KeySeq& seq, Context& ctx) const {
		auto out = ctx.out();
		const char* entry_separator = "";
		const char* const value_separator = newline_after_key ? "\n" : " ";

		auto write_entry = [&](auto&& key, auto&& value) {
			out = fmt::format_to(out, "{}{}:{}", entry_separator,
				std::forward<decltype(key)>(key), value_separator);
			ctx.advance_to(out);
			out = value_fmt.format(std::forward<decltype(value)>(value), ctx);
			entry_separator = "\n";
		};

		for(const auto& [key, value] : seq)
			write_entry(key, value);
		if constexpr(Policy == mnd::HasIdentity::Yes)
			write_entry(styled("IDENT", fg(rgb{0, 255, 152})), KeySeq::identity);

		return out;
	}
};
