#include "util/MPhysics.h"
#include "util/Geometry.h"
#include "util/TextUtils.h"

#include "monad/monad.hxx"

#include <algorithm>
#include <cassert>
#include <numeric>

using namespace phy;

bool Nucleus::valid() const noexcept {
	return A > 0 &&
		A >= Z &&
		mass_opt().is_some() &&
		N_electrons.value_or(0) <= Z;
}

double Nucleus::electron_mass() const noexcept {
	return N_electrons.map([this](int n) {
		const double binding = Z * Z * nuc::be
			* (std::min(n, 2) + std::max(n - 2, 0) / 4.0);
		return n * nuc::me - binding;
	}).value_or(0.0);
}

Option<double> Nucleus::mass_opt() const noexcept {
	const double m0 = phy::mass(A, Z);
	if(!std::isfinite(m0)) return mnd::None;

	return mnd::Some{ m0 + electron_mass() };
}

template<>
double Nucleus::mass<MassPolicy::TotalMass>() const {
	return mass_opt().unwrap_with([this]{
		return fmt::format("No tabulated mass for A={}, Z={}", A, Z);
	});
}

template<>
double Nucleus::mass<MassPolicy::Constituents>() const noexcept {
	return mass_opt().value_or(mass_of_constituents());
}

double Nucleus::mass_per_nucleon() const {
	return mass() / A;
}

double Nucleus::mass_of_constituents() const noexcept {
	if(A == 0 || Z > A) return NAN;
	return nuc::mp * Z + nuc::mn * (A - Z) + electron_mass();
}

Option<u32> Nucleus::charge_state() const noexcept {
	return N_electrons.and_then([this](u16 ne) -> Option<u32> {
		if(ne > Z) return mnd::None;
		return mnd::Some{Z - ne};
	});
}
u32 Nucleus::Q() const noexcept {
	return charge_state().value_or(Z);
}

Option<AtomicNumber> Nucleus::ChemElem() const noexcept {
	return ToAtomicNumber(Z);
}
std::string Nucleus::to_string() const noexcept {
	std::ostringstream oss;
	oss << *this;
	return oss.str();
}

std::string Nucleus::chem_to_string(
	Represent repr,
	bool add_nucleon_number
) const noexcept {
	return ChemElem()
		.map([this, repr, add_nucleon_number](AtomicNumber z) -> std::string {
			if(z == AtomicNumber::He && A == 4) {
				if(repr == Represent::Rootex)
					return "#alpha";
				else if(repr == Represent::Pythex)
					return R"(\alpha)";
				else
					return "α";
			}
			if(z == AtomicNumber::H && A == 1) { // proton
				if(repr == Represent::Pythex)
					return R"(\mathrm{p})";
				else
					return "p";
			}
			if(z == AtomicNumber::H && A == 2) { // deuteron
				if(repr == Represent::Pythex)
					return R"(\mathrm{d})";
				else
					return "d";
			}

			std::string_view symbol = magic_enum::enum_name(z);
			std::string extra = (add_nucleon_number
				? (repr == Represent::Rootex)
					? mnd::sstrcat("{}^{", mnd::utos(A), '}')
					: mnd::utos(A)
				: "");

			switch(repr) {
				case(Represent::Normal):
				case(Represent::Rootex):
					return std::move(extra) + std::string{symbol};
				case(Represent::Pythex):
					return mnd::sstrcat(
						R"(\mathrm{)", std::move(extra), symbol, '}');
				default:
					mnd::unreachable();
			}
		})
		.value_or("");
}

Nucleus Nucleus::get_ion(std::string_view str,
	bool bad_parse_is_error,
	const char* desc
) {
	if(!desc) ERROR("Description string is a nullptr? Pass \"\" empty string instead!\n");
	std::string_view view = mnd::trim(str);

	if(view == "p") return proton;
	if(view == "d") return deuteron;
	if(view == "α") return alpha;

	Option<u32> A = mnd::stou_munch(view);
	if(A.is_none()) {
		auto msg = fmt::format("mnd::RunsheetState::get_ion(desc: \"{}\") for input string: '{}', "
			"couldn't parse out the mass number (A). Got `None`. "
			"Setting the value to default: {}\n", desc, view, DEFAULT_A_PRIMARY);
		if(!bad_parse_is_error) {
			WARN("{}", msg);
		} else {
			throw std::invalid_argument(msg);
		}
		A = mnd::Some{DEFAULT_A_PRIMARY};
	}

	Option<u32> Z = phy::Z(view);
	if(Z.is_none()) {
		auto msg = fmt::format("mnd::RunsheetState::get_ion(desc: \"{}\") for input string: '{}' "
			"(current view: '{}'), "
			"couldn't parse out the atomic number (Z). Got `None`. "
			"Setting the value to default: {}\n", desc, str,
			view, DEFAULT_A_PRIMARY);
		if(!bad_parse_is_error) {
			WARN("{}", msg);
		} else {
			throw std::invalid_argument(msg);
		}
		Z = mnd::Some{DEFAULT_Z_PRIMARY};
	}
	
	/* Possible whitespaces before charge state */
	view = mnd::trim(view);
	
	/* Try to also parse the atomic charge.. Maybe not given. */
	Option<u32> Q = mnd::stou_munch(view);
	if(view.empty() or view[0] != '+')
		Q.reset();

	return ::phy::Nucleus {
		.A = A.unwrap(),
		.Z = Z.unwrap(),
		.N_electrons = Q.map([&Z](const u16 q) {
			return (Z.unwrap() >= q) ? (u16)(Z.unwrap() - q) : (u16)0;
		})
	};
	/* There can be more junk after the parse, but that's fine. */
}

bool phy::operator==(Nucleus const& lhs, Nucleus const& rhs) noexcept {
	return lhs.A == rhs.A &&
	       lhs.Z == rhs.Z &&
	       lhs.N_electrons == rhs.N_electrons;
}
bool phy::operator!=(Nucleus const& lhs, Nucleus const& rhs) noexcept {
	return !(lhs == rhs);
}

std::ostream& phy::operator<<(std::ostream& os, Nucleus const& n) {
	if(n.A == 0 || n.Z == 0)
		return os << "{}";
	if(n.Z >= n_chem_symbols)
		return os << "{invalid Z}";
	
	// E.g. 56Fe26+
	return os << n.A << chem_symbols[n.Z]
		<< n.charge_state().map([](u32 q) -> std::string {
			return mnd::utos(q) + "+";
		}).value_or("");
}

std::istream& phy::operator>>(std::istream& is, Nucleus& nucleus) {
	std::string token;
	if(is >> token)
		nucleus = Nucleus::get_ion(token, true, "phy::operator>>");

	return is;
}

Nucleus phy::operator&(Nucleus const& lhs, Nucleus const& rhs) {
	Option<u16> ne = lhs.N_electrons.
		and_then([&rhs](u16 value) -> Option<u16> {
			if(rhs.N_electrons.is_some())
				return mnd::Some{(u16)(value + rhs.N_electrons.unwrap())};
				/* Thanks C++ for having a retarded-ass rule that
				* u16 + u16 gives int. ROFLMAO.
				* If I'm too stupid to care for wrap-arounds then let me be stupid,
				* not have this idiotic rule of IMPLICIT promotions on binary ops.
				* Please God, get me to Rust I can't this anymore. */
			else
				return mnd::None;
		});

	return Nucleus {
		.A = lhs.A + rhs.A,
		.Z = lhs.Z + rhs.Z,
		.N_electrons = ne
	};
}

Nucleus& Nucleus::operator&=(Nucleus const& rhs) {
	*this = *this & rhs;
	return *this;
}

std::string phy::format_reaction(
	Nucleus::Represent repr,
	std::vector<const Nucleus*> const& input,
	std::vector<const Nucleus*> const& output,
	std::vector<std::string_view> extra_input,
	std::vector<std::string_view> extra_output
) {
	if(input.empty() or output.empty()) {
		ERROR("phy::format_reaction: either input or output vector of nuclei handles are empty!\n");
	}
	std::string text;

#define FMT_HELPR(ARG) \
	text += ARG.front()->chem_to_string(repr, true); \
	for(size_t i=1; i<ARG.size(); ++i) { \
		const Nucleus* n = ARG[i]; \
		if(!n) { ERROR("phy::format_reaction: some " #ARG " nucleus handle is nullptr?\n"); } \
		\
		text += std::string{" + "} + n->chem_to_string(repr, true); \
	} \
	for(auto view: extra_##ARG ) { \
		text += std::string{" + "} + std::string{view}; \
	}

	FMT_HELPR(input)
	text += ((repr == Nucleus::Represent::Rootex)? " \\rightarrow "
	       : (repr == Nucleus::Represent::Rootex)? " #rightarrow "
	       : " => ");
	FMT_HELPR(output)

	return text;
}
#undef FMT_HELPR
std::string phy::format_reaction(
	Nucleus::Represent repr,
	std::vector<Nucleus> const& input,
	std::vector<Nucleus> const& output,
	std::vector<std::string_view> extra_input,
	std::vector<std::string_view> extra_output
) {
	std::vector<const Nucleus*> ptr_input, ptr_output;
	for(const Nucleus& in : input)
		ptr_input.push_back(&in);
	for(const Nucleus& o : output)
		ptr_output.push_back(&o);
	
	return format_reaction(repr,
		ptr_input, ptr_output,
		extra_input, extra_output
	);
}

template<>
double phy::rho<phy::RhoExpressionType::full>(
	mnd::span<const Nucleus> daughters,
	mnd::span<const mnd::geom::Line3D> tracks
) {
	if constexpr(detail::debug_) {
		MND_ASSERT(daughters.size() == tracks.size() && daughters.size() > 1 &&
			"phy::rho(): nuclei span and tracks are unequal lengths?");
		[[maybe_unused]] bool valid_masses = std::all_of(daughters.cbegin(), daughters.cend(),
			[](const Nucleus& n) { return n.valid(); });
		MND_ASSERT(valid_masses &&
			"phy::rho(): nuclei span seems to have invalid daughter (can't take its mass)?");
	}
	
	const u32 N = (u32)daughters.size();
	const double M = std::accumulate(daughters.begin(), daughters.end(), 0.0,
		[](double sum, const auto& n) { return sum + n.mass(); });

	double rho2 = 0; /* [mrad]^2 */
	for(u32 i=0; i<N; ++i) {
		for(u32 j=i+1; j<N; ++j) {
			double mfactor =
				daughters[i].mass() * daughters[j].mass() / (M * mp);

			double theta = MRAD_CVT * tracks[i].AngleRelativeTo(tracks[j]);
			
			rho2 += mfactor * theta * theta;
		}
	}

	return std::sqrt(rho2);
}

template<>
double phy::rho<phy::RhoExpressionType::p>(
	mnd::span<const Nucleus> daughters,
	mnd::span<const mnd::geom::Line3D> tracks
) {
	if constexpr(detail::debug_) {
		MND_ASSERT(daughters.size() == tracks.size() && daughters.size() > 1 &&
			"phy::rho(): nuclei span and tracks are unequal lengths or length 0?");
		[[maybe_unused]] bool valid_masses = std::all_of(daughters.cbegin(), daughters.cend(),
			[](const Nucleus& n) { return n.valid(); });
		MND_ASSERT(valid_masses &&
			"phy::rho(): nuclei span seems to have invalid daughter (can't take its mass)?");
	}

	/* As per RNFOOTTrack convention. Heavy Ion (HI) must be at the front.
	 * The validity of the views we don't check here. Must be verified by the caller. */
	const u32 N = (u32)daughters.size() - 1; /* Number of protons. */
	const double Mh = daughters.front().mass();
	const double mass_frac = mp / Mh; /* < 1.0 */

	const mnd::geom::Line3D& heavy_track = tracks.front();

	double rho2 = 0; /* [mrad]^2 */
	for(u32 i=1; i <= N; ++i) {
		double theta_i = MRAD_CVT * heavy_track.AngleRelativeTo(tracks[i]);
		rho2 += theta_i * theta_i;
	}
	
	{
		double rho2_pp = 0;
		for(u32 i=1; i <= N; ++i) {
			for(u32 j=i+1; j <= N; ++j) {
				double theta_ij = MRAD_CVT * tracks[i].AngleRelativeTo(tracks[j]);
				rho2_pp += theta_ij * theta_ij;
			}
		}
		rho2_pp *= mass_frac;
		rho2 += rho2_pp;
	} // leave rho2_pp out of scope, to not mess up.

	return std::sqrt( rho2 / (1 + N * mass_frac) );
}

template<>
double phy::rho<phy::RhoExpressionType::equinuclear>(
	mnd::span<const Nucleus> daughters,
	mnd::span<const mnd::geom::Line3D> tracks
) {
	if constexpr(detail::debug_) {
		MND_ASSERT(daughters.size() == tracks.size() && daughters.size() > 1 &&
			"phy::rho(): nuclei span and tracks are unequal lengths or length 0?");
		[[maybe_unused]] bool valid_masses = std::all_of(daughters.cbegin(), daughters.cend(),
			[](const Nucleus& n) { return n.valid(); });
		MND_ASSERT(valid_masses &&
			"phy::rho(): nuclei span seems to have invalid daughter (can't take its mass)?");
	}
	
	/* The validity of the views we don't check here. Must be verified by the caller. */
	const u32 N = (u32)daughters.size(); /* Number of daughters. */
	const double M0 = daughters.back().mass();
	
	double rho2 = 0;
	for(u32 i=0; i < N; ++i) {
		for(u32 j=i+1; j < N; ++j) {
			double theta_ij = MRAD_CVT * tracks[i].AngleRelativeTo(tracks[j]);
			rho2 += theta_ij * theta_ij;
		}
	}

	return std::sqrt(
		M0 / (N*mp) * rho2
	);
}

/* In this case, the daughters are not clearly selected
 * and are probably unknown (only their charges, but not masses).
 * In this case, just take rho as the RMS of the angles w.r.t
 * the heavy-ion which is the first one... */
template<>
double phy::rho<phy::RhoExpressionType::unknown>(
	mnd::span<const Nucleus> daughters,
	mnd::span<const mnd::geom::Line3D> tracks
) {
	(void)daughters;
	/* As per RNFOOTTrack convention. Heavy Ion (HI) must be at the front.
	 * The validity of the view we don't check here. Must be verified by the caller. */
	const u32 N = (u32)tracks.size() - 1; /* Number of protons. */
	const mnd::geom::Line3D& heavy_track = tracks.front();

	double rho2 = 0; /* [mrad]^2 */
	for(u32 i=1; i <= N; ++i) {
		double theta_i = MRAD_CVT * heavy_track.AngleRelativeTo(tracks[i]);
		rho2 += theta_i * theta_i;
	}

	return std::sqrt(rho2);
}

double phy::rho(
	RhoExpressionType e,
	mnd::span<const Nucleus> daughters,
	mnd::span<const mnd::geom::Line3D> tracks
) {
	switch(e) {
		case(RhoExpressionType::p):
			return rho<RhoExpressionType::p>(daughters, tracks);
		case(RhoExpressionType::equinuclear):
			return rho<RhoExpressionType::equinuclear>(daughters, tracks);
		case(RhoExpressionType::full):
			return rho<RhoExpressionType::full>(daughters, tracks);
		case(RhoExpressionType::unknown):
			return rho<RhoExpressionType::unknown>(daughters, tracks);
		default:
			mnd::unreachable();
	}
}

