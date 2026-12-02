#pragma once

/* Here when referring to MeV/u, it is conventionally taken
 * as identical to MeV/A or AMeV. It is *never* total energy per 1u of mass. */

#include <cstdint>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <string_view>
#include <ostream>

#include "magic_enum/magic_enum.hpp"
#include "util/Option.hxx"
#include "util/FromChars.h"
#include "util/Geometry.h"
#include "magic_enum/magic_enum_iostream.hpp"
#include "StaticNuclearTable.hh"

namespace phy {

/* So that CLI.h can take std::map<K,V> key value as AtomicNumber.
 * This is needed for quick/hit/physics.cc compilation. */
using magic_enum::ostream_operators::operator<<;

template<typename T>
using Option = ::mnd::Option<T>;

using namespace std::string_literals;

constexpr static auto None = ::mnd::None;

namespace si {

inline constexpr double e  = 1.602176634e-19;   // C
inline constexpr double c  = 299792458.;        // m/s
inline constexpr double me = 9.1093837139e-31;  // kg
inline constexpr double u  = 1.66053906892e-27; // kg

} // namespace si

namespace nuc {

inline constexpr double e  = 1.0;           // Charge unit
inline constexpr double c  = 1.0;           // By default
inline constexpr double u  = 931.49410372;  // MeV/c^2
inline constexpr double me = 0.51099895069; // MeV/c^2
inline constexpr double be = 13.6e-6;       // MeV, binding energy of electron in 1H atom
inline constexpr double Tm = 299.792458;    // MeV/(e*c) , conversion for tesla-meter
inline constexpr double mp = mass<1,1>();   // MeV/c^2, proton mass
inline constexpr double mn = mass<1,0>();   // MeV/c^2, neutron mass

} // namespace nuc

inline constexpr double mp = nuc::mp;
inline constexpr double mn = nuc::mn;

namespace detail {
/* Allow doing runtime asserts for calulcations.
 * Most API otherwise just returns a quiet NAN on failure. */
inline constexpr bool debug_ = false;
} // namespace detail

template<typename T>
using Option = mnd::Option<T>;

/* Magnetic rigidity in [Tm]. */
struct Brho_t {
	double value;
};
struct Gamma_t {
	double value;
};
struct Beta_t {
	double value;
};
struct BetaGamma_t {
	double value;
};
/* Kinetic energy per nucleon [AMeV]. */
struct EKin_t {
	double value;
};
struct A_t {
	u32 value;
};
struct Z_t {
	u32 value;
};
struct Q_t {
	u32 value;
};


enum class AtomicNumber : u32 {
	H = 1, He,
	Li, Be, B, C, N, O, F, Ne,
	Na, Mg, Al, Si, P, S, Cl, Ar,
	K, Ca, Sc, Ti, V, Cr, Mn, Fe, Co, Ni,
	Cu, Zn, Ga, Ge, As, Se, Br, Kr,
	Rb, Sr, Y, Zr, Nb, Mo, Tc, Ru, Rh, Pd,
	Ag, Cd, In, Sn, Sb, Te, I, Xe,
	Cs, Ba, La, Ce, Pr, Nd, Pm, Sm, Eu, Gd,
	Tb, Dy, Ho, Er, Tm, Yb, Lu,
	Hf, Ta, W, Re, Os, Ir, Pt, Au, Hg,
	Tl, Pb, Bi, Po, At, Rn,
	Fr, Ra, Ac, Th, Pa, U, Np, Pu, Am, Cm,
	Bk, Cf, Es, Fm, Md, No, Lr,
	Rf, Db, Sg, Bh, Hs, Mt, Ds, Rg, Cn,
	Nh, Fl, Mc, Lv, Ts, Og
};

inline constexpr u32 n_chem_symbols =
	static_cast<u32>(AtomicNumber::Og) + 1;

namespace detail {
struct chem_symbol_table {
	char data[n_chem_symbols][3] = {{'\0'}};
};

inline constexpr auto chem_symbol_storage_ = []() constexpr {
	chem_symbol_table result{};

	for(const auto& entry : magic_enum::enum_entries<AtomicNumber>()) {
		const auto z = static_cast<u32>(entry.first);
		const auto name = entry.second;

		if(z == 0 || z >= n_chem_symbols || name.empty() || name.size() > 2)
			throw std::invalid_argument("Invalid chem element?");

		for(size_t i = 0; i < name.size(); ++i)
			result.data[z][i] = name[i];
	}

	return result;
}();
} // namespace detail

inline constexpr auto& chem_symbols = detail::chem_symbol_storage_.data;

inline constexpr mnd::Option<AtomicNumber> ToAtomicNumber(u32 value) noexcept {
	if(value < static_cast<u32>(AtomicNumber::H) ||
	   value > static_cast<u32>(AtomicNumber::Og))
		return mnd::None;

	return mnd::Some{static_cast<AtomicNumber>(value)};
}

inline constexpr mnd::Option<u32> GetZ(std::string_view symbol) noexcept {
	const char first  = symbol[0];
	const char second = symbol.size() >= 2 ? symbol[1] : '\0';

	/* Even tho strlen(chem_symbol[i]) can be 1, it's safe to access chem_symbol[1]
	 * since it will be just the null-terminator. */
	for(u32 z = 1; z < n_chem_symbols; ++z)
		if(chem_symbols[z][0] == first && chem_symbols[z][1] == second)
			return mnd::Some{z};

	return mnd::None;
}

/* Return back atomic number based on the `string_view` object provided.
 * Will mutate the view and move it one past, based on how many (1 or 2)
 * characters it munched to deduce the chemical element. */
inline constexpr mnd::Option<u32> Z(std::string_view& symbol) noexcept {
	if(symbol.size() >= 2) {
		/* Try to match symbols with 2 characters. */
		if(const auto z = GetZ(symbol.substr(0,2)); z.is_some()) {
			symbol.remove_prefix(2);
			return z;
		}
	}

	if(!symbol.empty()) {
		/* Try to match symbols with just 1 char. */
		if(const auto z = GetZ(symbol.substr(0,1)); z.is_some()) {
			symbol.remove_prefix(1);
			return z;
		}
	}

	return mnd::None;
}

enum class MassPolicy {
	TotalMass, /* Requires a tabulated mass. */
	Constituents /* Falls back to the sum of nucleon masses. */
};

struct Nucleus {
	static constexpr u32 DEFAULT_A_PRIMARY = 0;
	static constexpr u32 DEFAULT_Z_PRIMARY = 0;

	u32 A = DEFAULT_A_PRIMARY;
	u32 Z = DEFAULT_Z_PRIMARY;

	/* Number of electrons, possibly not given, which is indicated by the None variant.
	 * N_electrons == Some{0} means explicitly 0 electrons, which None represents 'likely' 0. */
	Option<u16> N_electrons;

	/* Must have A > 0, Z <= A, possibly N_electrons <= Z and defined mass. */
	bool valid() const noexcept;

	/* Returns the tabulated nuclear mass, if selected TotalMass policy. Throws on
	 * non-tabulated nucleus. Constituents policy defaults to simply A*mp + (A-N)*mn
	 * in this case and never throws. */
	template<MassPolicy P = MassPolicy::TotalMass>
	double mass() const noexcept(P == MassPolicy::Constituents);

	double mass_per_nucleon() const;

	/* Sum of the nucleon masses. Returns NaN for invalid nucleon counts. */
	double mass_of_constituents() const noexcept;

	/* Total mass contributed by the electrons. Evaluates to the electron mass
	 * minus the binding energy. */
	double electron_mass() const noexcept;

	inline constexpr double AoQ() const noexcept { return static_cast<double>(A) / Z; }

	/* Definitive charge state, based on N_electrons. If N_electrons is None, or
	 * bigger than Z, then yields None, else is Z-N_electrons.unwrap(). */
	Option<u32> charge_state() const noexcept;

	/* Charge state, based on N_electrons. If N_electrons is None, or invalid,
	 * yields the fully stripped nucleus, aka Q = Z, else is Z-N_electrons.unwrap(). */
	u32 Q() const noexcept;

	Option<AtomicNumber> ChemElem() const noexcept;
	std::string to_string() const noexcept;

	Nucleus& operator&=(Nucleus const& );
	
	enum struct Represent { Rootex = 1, Pythex = 2, Normal = 3 };

	/* Represent the nuclear charge as a chemical element, subjective to either
	 * [1]: Standard TLatex (ROOT)-like math formatting
	 * [2]: Standard Latex (Python)-like math formatting
	 * [3]: Usual format as used in text. */
	std::string chem_to_string(
		Represent repr = Represent::Normal,
		bool add_nucleon_number = true
	) const noexcept;

	/* Parse an isotope or the exact short names p (1H), d (2H), and α (4He).
	 * get_ion("16O6+") => Nucleus{ .A = 16, .Z = 8, .N_electrons = Some{2} }
	 * get_ion("")      => Nucleus{ .A = DEFAULT_A_PRIMARY, .Z = DEFAULT_Z_PRIMARY, .N_electrons = None }
	 * , second argument converts a bad parse into an std::invalid_argument throw.
	 * Third argument is only a description string for a possible error message. */
	[[ nodiscard ]]
	static Nucleus get_ion(std::string_view str,
		bool bad_parse_is_error = false,
		const char* desc = ""
	);
private:
	Option<double> mass_opt() const noexcept;
};

template<> double Nucleus::mass<MassPolicy::TotalMass>() const;
template<> double Nucleus::mass<MassPolicy::Constituents>() const noexcept;

inline constexpr Nucleus proton   {1, 1, mnd::None};
inline constexpr Nucleus deuteron {2, 1, mnd::None};
inline constexpr Nucleus alpha    {4, 2, mnd::None};

bool operator==(Nucleus const& , Nucleus const& ) noexcept;
bool operator!=(Nucleus const& , Nucleus const& ) noexcept;
std::ostream& operator<<(std::ostream& , Nucleus const& );
std::istream& operator>>(std::istream& , Nucleus& );

/* Perform a "fusion" of two nuclei. */
Nucleus operator&(Nucleus const& , Nucleus const& );

/* Format a nuclear reaction. */
std::string format_reaction(
	Nucleus::Represent,
	std::vector<const Nucleus*> const& ,
	std::vector<const Nucleus*> const& ,
	std::vector<std::string_view> = {},
	std::vector<std::string_view> = {}
);
std::string format_reaction(
	Nucleus::Represent,
	std::vector<Nucleus> const&,
	std::vector<Nucleus> const&,
	std::vector<std::string_view> = {},
	std::vector<std::string_view> = {}
);

namespace literals {
inline Nucleus operator""_n(const char* text, std::size_t size) {
	return Nucleus::get_ion(
		std::string_view{text, size},
		true,
		"operator\"\"_n"
	);
}
} // namespace literals

namespace detail {
inline constexpr double beta_from_betagamma_sq(double beta_gamma2) noexcept {
	return sqrt( beta_gamma2 / (1 + beta_gamma2) );
}
inline constexpr double beta_from_betagamma(double beta_gamma) noexcept {
	return beta_gamma / sqrt(1 + beta_gamma * beta_gamma);
}

/* (βγ)² = ( K*A/(mc²) + 1)² -1 */
inline double beta_gamma_sq(Nucleus const& n, EKin_t K) {
	const double m = n.mass();
	const double tmp = (K.value * n.A)/m + 1;
	return tmp*tmp - 1;
}
inline double beta_gamma_sq(EKin_t K) noexcept {
	constexpr double uc2 = nuc::u * nuc::c * nuc::c;
	const double tmp = (K.value / uc2) + 1;
	return tmp*tmp - 1;
}
}; // namespace detail

/* In the following public functions, every single argument
 * is strongly typed. Return value is always a `double` though. */

inline double Gamma(Beta_t beta) noexcept {
	if constexpr(detail::debug_) {
		if(beta.value >= 1 || beta.value < 0)
			MND_THROW("Requested beta velocity {:.2f} out of bounds.", beta.value);
	}
	if(beta.value >= 1) return std::numeric_limits<double>::infinity();
	if(beta.value < 0)  return NAN;
	return 1.0 / std::sqrt(1.0 - beta.value * beta.value);
}
inline double BetaGamma(Beta_t beta) noexcept {
	return beta.value * Gamma(beta);
}

inline double BetaGamma(Nucleus const& n, Brho_t brho) {
	const double m = n.mass();
	return brho.value * n.Q() * nuc::Tm / m;
}
inline double BetaGamma(Nucleus const& n, EKin_t K) {
	return sqrt(detail::beta_gamma_sq(n,K));
}
inline double BetaGamma(EKin_t K) noexcept {
	return sqrt(detail::beta_gamma_sq(K));
}

inline double Beta(Nucleus const& n, Brho_t brho) {
	const double beta_gamma = BetaGamma(n, brho);
	return detail::beta_from_betagamma(beta_gamma);
}
inline double Beta(Nucleus const& n, EKin_t K) {
	const double beta_gamma_sq = detail::beta_gamma_sq(n,K);
	return detail::beta_from_betagamma_sq(beta_gamma_sq);
}
inline double Beta(EKin_t K) noexcept {
	const double beta_gamma_sq = detail::beta_gamma_sq(K);
	return detail::beta_from_betagamma_sq(beta_gamma_sq);
}

inline double AoQ(Brho_t R, BetaGamma_t bg) noexcept {
	constexpr double tm_over_uc = nuc::Tm / (nuc::u * nuc::c);
	return R.value/bg.value * tm_over_uc;
}
inline double AoQ(Brho_t R, Beta_t b) noexcept {
	const double bg = BetaGamma(b);
	return AoQ(R, BetaGamma_t{bg});
}
inline double AoQ(Brho_t R, EKin_t K) noexcept {
	const double bg = BetaGamma(K);
	return AoQ(R, BetaGamma_t{bg});
}

/* Kinetic energy per nucleon, if (Nucleus,beta) are known. */
inline double EKin(Nucleus const& n, Beta_t beta) {
	const double bg = BetaGamma(beta);
	const double frac = std::max(sqrt(bg*bg + 1.0) - 1.0, 0.0);
	return frac * n.mass_per_nucleon();
}
/* Kinetic energy per nucleon, if (Nucleus,brho) are known. */
inline double EKin(Nucleus const& n, Brho_t brho) {
	const double bg = BetaGamma(n, brho);
	const double frac = std::max(sqrt(bg*bg + 1.0) - 1.0, 0.0);
	return frac * n.mass() / n.A;
}

/* Calculate the ρ-value given a sequence of tracks and masses.
 * The base equation used is the general one, as used by k14y23:
 * [0]: ρ = sqrt( sum_{i=1}^N sum_{j=i+1}^N  m(i)*m(j)/(M * mp) * θ(i,j)^2 )
 * The equation used can also be specified, for either [1] N proton-decays,
 * e.g.: 8C -> 4He + p + p + p + p
 * , or [2] breakup into N identical particles,
 * e.g.: 9C -> 3He + 3He + 3He
 * [1]: ρ = 1/sqrt(1 + N*mp/mH) sqrt{ sum_{i=1}^N θ(H,pi)^2 + (mp/mH) sum_{i=1}^N sum_{j=i+1}^N θ(pi,pj)^2 }
 * [2]: ρ = sqrt{m0 / (N*mp)} * sqrt{ sum_{i=1}^N sum_{j=i+1}^N θ(i,j)^2 } */
enum class RhoExpressionType : u32 {
	full        = 0, // Reaction: X => y_1 + y_2 + ... + y_N
	p           = 1, // Reaction: X => Y + Np
	equinuclear = 2, // Reaction: X => N y
	unknown     = 3, // Ditto
};

/* Conversion factor from standard mnd::geom API (which gives [rad]) */
inline constexpr double MRAD_CVT = 1'000.0;

template<enum RhoExpressionType = RhoExpressionType::full>
double rho(mnd::span<const Nucleus> , mnd::span<const mnd::geom::Line3D> );

template<> double rho<RhoExpressionType::full>(
	mnd::span<const Nucleus> ,
	mnd::span<const mnd::geom::Line3D>
);
template<> double rho<RhoExpressionType::p>(
	mnd::span<const Nucleus> ,
	mnd::span<const mnd::geom::Line3D>
);
template<> double rho<RhoExpressionType::equinuclear>(
	mnd::span<const Nucleus> ,
	mnd::span<const mnd::geom::Line3D>
);
template<> double rho<RhoExpressionType::unknown>(
	mnd::span<const Nucleus> ,
	mnd::span<const mnd::geom::Line3D>
);
double rho(
	RhoExpressionType ,
	mnd::span<const Nucleus> ,
	mnd::span<const mnd::geom::Line3D>
); // Runtime variant.

namespace literals {

inline constexpr Brho_t operator""_brho(long double value) noexcept {
	return { static_cast<double>(value) };
}

} // namespace literals


} // namespace phy
