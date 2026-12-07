#pragma once

#include <cstdint>
#include <cstring>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <array>
#include <variant>
#include <filesystem>
#include <mutex>

#include "RtypesCore.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TColor.h"
#include "TPad.h"
#include "TLatex.h"
#include "TGClient.h"
#include <TGaxis.h>
#include "TLine.h"
#include "TCanvas.h"

#include "util/GaussFitMax.hxx"
#include "util/Option.hxx"
#include "monad/accessories/typedefs.hxx"

namespace mnd::detail {

inline const char* skip_whitespace(const char* str) noexcept {
	while(*str and isspace(*str)) {
		++str;
	}
	return str;
}

inline std::string strip_square_brackets(std::string_view s) noexcept {
	std::string out;
	out.reserve(s.size());

	bool in_brackets = false;
	for(char ch : s) {
		if(!in_brackets) {
			if(ch == '[') {
				in_brackets = true;
			} else {
				out.push_back(ch);
			}
		} 
		else {
			if(ch == ']') in_brackets = false;
		}
	}
	return out;
}

/* Collapse all consecutive sequences of non-alphanumberic char to a single '_'.
 * Also trims leading/trailing whitespace by default. */
inline std::string nonalnum_to_underscore(std::string_view s) noexcept {
	std::string out;
	out.reserve(s.size());

	auto is_non_alnum = [](const char c) -> bool { return !std::isalnum(c); };

	bool prev_was_ws = true; // treat leading ws as "already ws" -> no leading underscore
	for(char ch : s) {
		if(is_non_alnum(ch)) {
			if(!prev_was_ws) out.push_back('_');
			prev_was_ws = true;
		} else {
			out.push_back( (char)std::tolower(ch) );
			prev_was_ws = false;
		}
	}

	// remove trailing underscores
	while(!out.empty() && out.back() == '_') out.pop_back();
	
	return out;
}

} // namespace mnd::detail

namespace mnd::col {

std::string ansi_rgb(u8 , u8 , u8 );

struct RGBA {
	constexpr static double MAX_V
		= static_cast<double>( std::numeric_limits<u8>::max() );
	
	double r = 0.0;
	double g = 0.0;
	double b = 0.0;
	double a = 1.0; // opacity or visibility, 0% to 100%
	/* transparency = 1 - opacity */

	constexpr RGBA() = default;
	constexpr RGBA(double r_, double g_, double b_, double a_ = 1.0) :
		r(r_), g(g_), b(b_), a(a_) {}
	
	constexpr RGBA(u8 r_, u8 g_, u8 b_, double a_ = 1.0) :
		r( r_ / MAX_V ), g( g_ / MAX_V ), b( b_ / MAX_V ), a(a_) {}
	
	RGBA(Color_t ); /* ROOT palette/index color, e.g. kRed+1. No constexpr as it touches gROOT. */

	/* No RBGA(u32 ) ctor, as that would be ambiguous with the ctor above. */

	/* Preserve the old ORGB packed representation: 0xTTRRGGBB, where
	 * TT is transparency (0 = opaque, ff = fully transparent). */
	inline constexpr static RGBA from_packed(u32 value) noexcept {
		const double b = (value & 0xffu) / MAX_V; value >>= 8;
		const double g = (value & 0xffu) / MAX_V; value >>= 8;
		const double r = (value & 0xffu) / MAX_V; value >>= 8;
		const double a = std::max(1.0 - (value & 0xffu) / MAX_V, 0.0);
		return {r, g, b, a};
	}
	static Color_t hex_to_col(u32 val) noexcept;

	u32 pack() const noexcept;

	/* Get the color code (Color_t) that ROOT color handlers expect. */
	Int_t GetColorCode() const;
	void ApplyFill(TH1* h) const;
};
/* Either format supported: 'r,g,b,a' as decimals or 0xTTRRGGBB,
 * where by default 'a' is 1.0 */
std::istream& operator>>(std::istream&, RGBA& );
template<bool pretty = true>
std::ostream& operator<<(std::ostream&, const RGBA& );

struct Opacity {
	double value;
};
std::istream& operator>>(std::istream&, Opacity& );

namespace literals {
inline constexpr RGBA operator""_c(unsigned long long int value) noexcept {
	return mnd::col::RGBA::from_packed(static_cast<u32>(value));
}
inline constexpr Opacity operator""_o(long double value) noexcept {
	return { static_cast<double>(value) };
}

/* ^^^^ fun and obvious fact (often forgotten): to be used at comptime, a constexpr
 * function MUST be inline, otherwise the callsite can only be resolved at link time, when it's
 * already too late. */

} // namespace literals

/* Resets the previous opacity of the color object. */
inline constexpr RGBA operator+(RGBA col, Opacity opacity) {
	col.a = std::clamp(opacity.value, 0.0, 1.0);
	return col;
}

/* Get a sequential color code back */
Color_t Col(u32 );

RGBA next_col();
RGBA rand_col();

} // namespace mnd::col

extern template std::ostream& mnd::col::operator<< <true >(std::ostream&, const mnd::col::RGBA& );
extern template std::ostream& mnd::col::operator<< <false>(std::ostream&, const mnd::col::RGBA& );

namespace mnd {
namespace style {

using Map = std::map<std::string, std::string>;

struct UpperAxis {
	inline constexpr static std::string_view descr =
		"Use 'key:value;key:value'. Omitted keys keep their defaults.\n"
		"  option --> ROOT TGaxis draw options\n"
		"  tick_size --> Major tick length as a fraction of the axis length\n"
		"  n_divisions --> ROOT division code or major,semimajor[,minor] counts\n"
		"  line_width --> Line width for the axis and ticks\n"
		"For example, --upper-axis-style='tick_size:0.035;n_divisions:210;line_width:2'";
	static UpperAxis from(const Map& );

	mnd::Option<std::string> option;
	mnd::Option<f32> tick_size;
	mnd::Option<NonZeroI32> n_divisions;
	mnd::Option<NonZeroI32> line_width;
};

struct Line {
	enum class Position { top , bottom };
	inline constexpr static std::string_view descr =
		"Omitted style keys keep their defaults.\n"
		"  x0, y0         Start in histogram coordinates. Default to the lower-left frame corner.\n"
		"  angle          Angle in degrees from the horizontal. Defaults to 90.\n"
		"  length         Fraction of the frame height. Defaults to the frame edge.\n"
		"  line_width     ROOT line width, rounded to the nearest integer\n"
		"  line_style     ROOT line style code\n"
		"  line_color     Line color as hex or r,g,b[,a]. Defaults to black.\n"
		"  text           Optional ROOT TLatex label\n"
		"  text_color     Label color as hex or r,g,b[,a]. Defaults to black.\n"
		"  text_loc       Fraction along the visible line from 0 to 1. Defaults to 0.5.\n"
		"  text_position  top or bottom. Defaults to top.\n"
		"  text_sep       Label gap as a fraction of the frame height";
	static Line from(const Map& );

	mnd::Option<f32> line_width;
	mnd::Option<std::string> text;
	mnd::Option<f32> text_loc; // from 0 to 1. 0 is (x0,y0) and 1 is the end of the line
	Position text_position = Position::top; // if a line is horizontal then text is on top. For 90deg, is on left.
	mnd::Option<f32> text_sep; // Gap as a fraction of the frame height.
	mnd::Option<f32> x0; // starting location, in x. If none then is set to y-axis position
	mnd::Option<f32> y0; // starting location, in y. If none then is set to x-axis position.
	mnd::Option<f32> angle;  // line angle in degrees. Default is 90deg == vertical. Angle assumed to be [0,180> .
	mnd::Option<f32> length; // Fraction of the frame height. Defaults to the frame edge.
	mnd::Option<i32> line_style;
	mnd::Option<col::RGBA> line_color;
	mnd::Option<col::RGBA> text_color;
};
} // namespace style

namespace hist {

struct TH1B {
protected:
	/* Only hard-constructed objects are top of the hierarchy. */
	TH1B() : _parent(nullptr) {}
	
	virtual ~TH1B() = default;
	TH1B* _parent;

	static std::mutex g_lock;
};

} // namespace hist
} // namespace mnd

#define MND_FWD_DRAW(inner) \
	inline void Draw(Option_t* options = "") { \
		h.Draw(options); \
		if(gPad) gPad->SetGrid(); \
	}

#define MND_FWD_FCN(fcn, inner) \
	template<typename... Ts> \
	auto fcn(Ts&&... args) { return inner.fcn( std::forward<Ts>(args)... ); }

struct TH1P : public mnd::hist::TH1B {
	using inner_type = TH1D;
	
	inner_type h;

	TH1P() = delete;
	
	template<typename... Ts> [[ nodiscard ]]
	TH1P(const char* label, mnd::col::RGBA col, Ts&&... args) : mnd::hist::TH1B()
	{
		const char* semicolon = strchr(label, ';');
		if(semicolon)
			throw std::invalid_argument(Form("Label input to 'TH1P' must not contain ';' semicolon delimiter! Received: \'%s\'", label));

		std::string xlabel, hname_extra, title_extra;
		
		// Possible `(( ))` block
		const char* bracket_open = strstr(label, "((");
		if(bracket_open !=  nullptr) {
			const char* bracket_close = strstr(bracket_open, "))");
			if(bracket_close == nullptr)
				throw std::invalid_argument(Form("Label input to 'TH1P' contains bracket open \"((\" "
					"delimiter but not the closing one \"))\" after the opening bracket. Received: \'%s\'", label));
			if(std::distance(bracket_open, bracket_close) <= 2)
				throw std::invalid_argument(Form("Label input to 'TH1P' has empty block inside \"((\" and \"))\" brackets? Received: \'%s\'", label));
			hname_extra = std::string(bracket_open+2, bracket_close);
			label = bracket_close+2;
			label = mnd::detail::skip_whitespace(label);
		}

		// Possible `@` separator
		const char* at = strchr(label, '@');
		if(at != nullptr) {
			xlabel = std::string(label, at);
			title_extra = std::string(at+1);
		} else {
			xlabel = std::string(label);
		}
		
		std::string xs = mnd::detail::strip_square_brackets( xlabel );
		std::string hname = hname_extra + "_"
			+ mnd::detail::nonalnum_to_underscore(xs);
		
		h = inner_type(hname.c_str(), "", std::forward<Ts>(args)...);
		h.SetDirectory(nullptr);

		std::stringstream title;
		title << xs;
		if(title_extra.length() > 0)
			title << " (" << title_extra << ')';
		h.SetTitle(Form("%s;%s;%s", title.str().c_str(), xlabel.c_str(), "Count") );
		h.GetYaxis()->SetTitleOffset(1.0);

		col.ApplyFill(&h);
		h.SetLineColor(kBlack);
		h.SetLineWidth(2);
	}

	/* The trick is to take array *by value*, so that it has better match than generic Ts&&. */
	template<typename F, typename... Ts>
	TH1P(const char* label, mnd::col::RGBA col, std::array<F,3> bounds_x, Ts&&... args)
		: TH1P(label, col, bounds_x[0], bounds_x[1], bounds_x[2], std::forward<Ts>(args)...) {}
	template<typename U, typename F, typename... Ts>
	TH1P(const char* label, mnd::col::RGBA col, U nbins, std::array<F,2> bounds_x, Ts&&... args)
		: TH1P(label, col, nbins, bounds_x[0], bounds_x[1], std::forward<Ts>(args)...) {}

	TH1P(const TH1P & );
	TH1P& operator=(const TH1P & );
	TH1P(TH1P&& ) = delete;
	TH1P& operator=(TH1P &&) = delete;
	~TH1P();

	/* Forward only Fill and Draw methods. Don't care about others. */
	MND_FWD_DRAW(h);
	MND_FWD_FCN(Fill, h);

	/* Special Draw method. To also allow for the upper transformed x-axis.
	 * First  argument is the forward mapping x' = f(x) ,
	 * Second argument is the inverse mapping x  = g(x') ,
	 * where x is the standard lower x-axis,
	 * and x' is the transformed upper axis. Mapping f(x) must be monotonic and invertible. */
	void Draw(
		std::function<double(double)> fwd, // x'= f(x) , lower x  → upper x'
		std::function<double(double)> bck, // x = g(x'), upper x' → lower x
		const char* top_title = "",
		Option_t* options = "",
		mnd::style::UpperAxis style = {}
	);

	/* Call after drawing the histogram. The histogram owns the line and its label.
	 * Returns nullptr when there is no visible segment in the current frame. */
	TLine* DrawLine(const mnd::style::Line& );

	/* Draw while also fitting a small gauss-chan 🥺 👉👈 around the peak value. */
	inline auto DrawAndFit (
		double side_ratio = GAUSS_FIT_SIDE_RATIO_DEFAULT,
		mnd::col::RGBA col = kRed,
		Width_t line_width = 2, // type: short
		u32 niter = 2,
		Verbosity v = Verbosity::SILENT
	) -> decltype( GaussFitMax(std::declval<TH1D*>()) ) {
		auto fitresult   = GaussFitMax(&h, side_ratio, niter, v);
		const auto& res = fitresult.first;
		const double A     = res[0];
		const double mu    = res[1];
		const double sigma = res[2];

		const double m_  = h.GetXaxis()->GetBinCenter( h.GetMaximumBin() );
		const double s_  = h.GetStdDev();
		const double xlo = m_ - side_ratio * s_;
		const double xhi = m_ + side_ratio * s_;

		auto* f = new TF1 (
			Form("extern_gaus[%.1f]:%s", side_ratio, h.GetName()),
			"[0]*exp(-0.5*((x-[1])/[2])^2)",
			xlo, xhi
		);
		
		f->SetParameters(A, mu, sigma);
		f->SetParNames("A", "#mu", "#sigma");
		f->SetLineColor( col.GetColorCode() );
		f->SetLineWidth( line_width );

		this->Draw();
		f->Draw("same");

		return fitresult;
	}

	inline bool IsInside(double x) const noexcept {
		return (
			x >= h.GetXaxis()->GetXmin() &&
			x <  h.GetXaxis()->GetXmax()
		);
	}
	
	inline auto FillInside(double x) {
		if(IsInside(x)) return this->Fill(x);
		else return -1;
	}
	inline auto FillInside(double x, double w) {
		if(IsInside(x)) return this->Fill(x, w);
		else return -1;
	}

	void AppendToTitle(std::string_view );
	void AppendToAxisTitle(std::string_view );

	/* Implicit ref cvt */
	inline operator inner_type&()             noexcept { return h; }
	inline operator const inner_type&() const noexcept { return h; }

	/* Implicit pointer cvt */
	inline operator inner_type*()             noexcept { return &h; }
	inline operator const inner_type*() const noexcept { return &h; }

	inline inner_type* operator->() noexcept { return &h; }
	inline inner_type& operator*()  noexcept { return h; }
	inline const inner_type* operator->() const noexcept { return &h; }
	inline const inner_type& operator*()  const noexcept { return h; }

}; // TH1P

/* Wrapper to pretty-decorate standard CERN ROOT histograms
 * based on label and its rules. 
 * Ctor API example:
 * >> TH2P h("SCI21X [mm]:SCI22X [mm]", ... )
 * will create a interally a hist:
 * TH2D("sci21x.v.sci22x", "SCI21X vs. SCI22X", ... )
 * ... and set the titles appropriately. */
struct TH2P : public mnd::hist::TH1B {
	using inner_type = TH2D;
	inner_type h;

	TH2P() = delete;

	template<typename... Ts> [[ nodiscard ]]
	TH2P(const char* label, Ts&&... args) : mnd::hist::TH1B()
	{
		const char* colon = strchr(label, ':');
		const char* semicolon = strchr(label, ';');
		if(!colon)
			throw std::invalid_argument(Form("Label input to 'TH2P' must contain ':' delimiter! Received: '%s'", label));
		if(semicolon)
			throw std::invalid_argument(Form("Label input to 'TH2P' must not contain ';' semicolon delimiter! Received: '%s'", label));

		std::string xlabel, ylabel, hname_extra, title_extra;
		
		// Possible `(( ))` block
		const char* bracket_open = strstr(label, "((");
		if(bracket_open !=  nullptr) {
			const char* bracket_close = strstr(bracket_open, "))");
			if(bracket_close == nullptr)
				throw std::invalid_argument(Form("Label input to 'TH2P' contains bracket open \"((\" "
					"delimiter but not the closing one \"))\" after the opening bracket. Received: '%s'", label));
			if(std::distance(bracket_open, bracket_close) <= 2)
				throw std::invalid_argument(Form("Label input to 'TH2P' has empty block inside \"((\" and \"))\" brackets? Received: \'%s\'", label));
			hname_extra = std::string(bracket_open+2, bracket_close);
			label = bracket_close+2;
			label = mnd::detail::skip_whitespace(label);
		}

		ylabel = std::string(label, colon);

		// Possible `@` separator
		const char* at = strchr(label, '@');
		if(at != nullptr) {
			xlabel = std::string(colon+1, at);
			title_extra = std::string(at+1);
		} else {
			xlabel = std::string(colon+1);
		}
		std::string ys = mnd::detail::strip_square_brackets( ylabel );
		std::string xs = mnd::detail::strip_square_brackets( xlabel );
		
		std::string hname = hname_extra + "_" 
			+ mnd::detail::nonalnum_to_underscore(ys) + ".v." + mnd::detail::nonalnum_to_underscore(xs);
		
		h = inner_type(hname.c_str(), "", std::forward<Ts>(args)...);
		h.SetDirectory(nullptr);

		std::stringstream title;
		title << ys << " vs. " << xs;
		if(title_extra.length() > 0)
			title << " (" << title_extra << ')';
		h.SetTitle(Form("%s;%s;%s", title.str().c_str(), xlabel.c_str(), ylabel.c_str()) );
		h.GetYaxis()->SetTitleOffset(1.0);
	}
	template<typename F1, typename F2, typename... Ts>
	TH2P(const char* label, std::array<F1,3> bounds_x, std::array<F2,3> bounds_y, Ts&&... args)
		: TH2P(label, bounds_x[0], bounds_x[1], bounds_x[2], bounds_y[0], bounds_y[1], bounds_y[2],
			std::forward<Ts>(args)...) {}
	template<typename F, typename N, typename L, typename H, typename... Ts>
	TH2P(const char* label, std::array<F,3> bounds_x, N y_nbins, L y_lo, H y_hi, Ts&&... args)
		: TH2P(label, bounds_x[0], bounds_x[1], bounds_x[2], y_nbins, y_lo, y_hi,
			std::forward<Ts>(args)...) {}
	template<typename N, typename L, typename H, typename F, typename... Ts>
	TH2P(const char* label, N x_nbins, L x_lo, H x_hi, std::array<F,3> bounds_y, Ts&&... args)
		: TH2P(label, x_nbins, x_lo, x_hi, bounds_y[0], bounds_y[1], bounds_y[2],
			std::forward<Ts>(args)...) {}
	template<typename U1, typename F1, typename F2, typename... Ts>
	TH2P(const char* label, U1 nbins_x, std::array<F1,2> bounds_x, std::array<F2,3> bounds_y, Ts&&... args)
		: TH2P(label, nbins_x, bounds_x[0], bounds_x[1], bounds_y[0], bounds_y[1], bounds_y[2],
			std::forward<Ts>(args)...) {}
	template<typename U1, typename F1, typename U2, typename F2, typename... Ts>
	TH2P(const char* label, U1 nbins_x, std::array<F1,2> bounds_x, U2 nbins_y, std::array<F2,2> bounds_y, Ts&&... args)
		: TH2P(label, nbins_x, bounds_x[0], bounds_x[1], nbins_y, bounds_y[0], bounds_y[1],
			std::forward<Ts>(args)...) {}
	template<typename F1, typename U2, typename F2, typename... Ts>
	TH2P(const char* label, std::array<F1,3> bounds_x, U2 nbins_y, std::array<F2,2> bounds_y, Ts&&... args)
		: TH2P(label, bounds_x[0], bounds_x[1], bounds_x[2], nbins_y, bounds_y[0], bounds_y[1],
			std::forward<Ts>(args)...) {}


	TH2P(const TH2P & );
	TH2P& operator=(const TH2P & );
	TH2P(TH2P&& ) = delete;
	TH2P& operator=(TH2P &&) = delete;
	~TH2P();

	/* Forward only Fill and Draw methods. Don't care about others. */
	MND_FWD_DRAW(h);
	MND_FWD_FCN(Fill, h);

	enum EOrientation_ { X = 0, Y = 1 };
	/* Special Draw method. To also allow for the upper transformed x-axis,
	 * or the right transformed y-axis.
	 * First argument is the mapping x' = f(x),
	 * Second argument is the inverse mapping x = g(x') ,
	 * where x is the standard lower x-axis,
	 * and x' is the transformed upper axis. Mapping f(x) must be monotonic and invertible. */
	template<EOrientation_ = X>
	void Draw(
		std::function<double(double)> fwd, // x'= f(x) , lower x  → upper x'
		std::function<double(double)> bck, // x = g(x'), upper x' → lower x
		const char* title = "",
		Option_t* options = "",
		mnd::style::UpperAxis style = {}
	);

	/* Same ownership and clipping as TH1P::DrawLine. */
	TLine* DrawLine(const mnd::style::Line& );

	inline bool IsInside(double x, double y) const noexcept {
		return (
			x >= h.GetXaxis()->GetXmin() &&
			x <  h.GetXaxis()->GetXmax() &&
			y >= h.GetYaxis()->GetXmin() &&
			y <  h.GetYaxis()->GetXmax()
		);
	}
	auto FillInside(double x, double y) {
		if(IsInside(x,y)) return this->Fill(x,y);
		else return -1;
	}
	auto FillInside(double x, double y, double w) {
		if(IsInside(x,y)) return this->Fill(x,y, w);
		else return -1;
	}
	
	void AppendToTitle(std::string_view );

	template<EOrientation_ = X>
	void AppendToAxisTitle(std::string_view );

	/* Implicit ref cvt */
	operator inner_type&()             noexcept { return h; }
    operator const inner_type&() const noexcept { return h; }

	/* Implicit pointer cvt */
	operator inner_type*()             noexcept { return &h; }
    operator const inner_type*() const noexcept { return &h; }

	inner_type* operator->() noexcept { return &h; }
	inner_type& operator*()  noexcept { return h; }
	const inner_type* operator->() const noexcept { return &h; }
	const inner_type& operator*()  const noexcept { return h; }

}; // TH2P
template<>
void TH2P::Draw<TH2P::X>(
	std::function<double(double)>,
	std::function<double(double)>,
	const char*,
	Option_t*,
	mnd::style::UpperAxis
);

template<>
void TH2P::Draw<TH2P::Y>(
	std::function<double(double)>,
	std::function<double(double)>,
	const char*,
	Option_t*,
	mnd::style::UpperAxis
);
template<> void TH2P::AppendToAxisTitle<TH2P::X>(std::string_view );
template<> void TH2P::AppendToAxisTitle<TH2P::Y>(std::string_view );

namespace mnd::type_traits {

template<typename T, typename = void>
struct is_text_sequence : std::false_type {};

template<typename T>
struct is_text_sequence<T,
		std::void_t<
			typename std::decay_t<T>::value_type
		>
	> : std::bool_constant<
			std::is_convertible_v<
				typename std::decay_t<T>::value_type const&,
				std::string_view
			>
		>
	{};

template<typename T>
inline constexpr bool is_text_sequence_v = is_text_sequence<T>::value;

} // namespace mnd::type_traits

/* This instance is thread-unsafe! But anyway if some psycho like me uses latex'ing
 * in multithreaded/async, they should start touching grass. Honest opinion.
 * Also - very badly written API. I apologise.. */
struct PLatex {
	static constexpr double MAX_H = 0.9;
	static constexpr double MIN_H = 0.1;
	static constexpr double START_X = 0.1;
	u32 N;
	u32 current_text_index;
	TLatex latex;
    std::string __temporary {};

	/* Ts is one the: std::string/std::string_view/const char* or a range of it. */
	template<typename... Ts>
	PLatex(double textsize, Ts&&... texts) : N((...+ TextCount(texts)))
	{
		assert(textsize > 0 && "First argument to PLatex ctor must be textsize > 0.");

		latex.SetNDC();
		latex.SetTextSize(textsize);
		current_text_index = 0;
		(..., DrawOne( std::forward<Ts>(texts) ));
		gPad->Modified();
		gPad->Update();
	}
	template<
		typename T,
	    typename std::enable_if_t<std::is_convertible_v<T, std::string_view>>* = nullptr
	> void DrawOne(T&& text) {
		double height = MAX_H - current_text_index * (MAX_H - MIN_H) / (N-1);
		if(!std::isfinite(height)) height = (MAX_H + MIN_H) / 2;

		latex.DrawLatex(START_X, height, to_const_char( std::forward<T>(text) ));
		++current_text_index;
	}
	/* Special overload for a sequence of texts. */
	template<typename T>
	void DrawOne(mnd::span<T> text_sequence) {
		static_assert(std::is_convertible_v<T const&, std::string_view>);
		for(const auto& text : text_sequence) {
			DrawOne(std::string_view{text});
		}
	}

	/* Small routine to convert random-C++ text back into non-dangling `const char*` range.
	 * Also doing things such as replacing different color palettes and ansi codes
	 * to ROOT-valid styles. */
	template<typename T> 
	const char* to_const_char(T&& text) {
		/* Tricky, because std::string_view isn't null-terminated by default, and it cannot mutate
		 * the underlying object before taking a local copy first. However, if we materialize a proper std::string
		 * locally here, its `.c_str()` reference dangles when this call returns, and the caller needs a proper reference. */ 
		__temporary = std::string( std::forward<T>(text) );
		
		ParseProperTLatex();
		return __temporary.c_str();
	}

	inline void ParseProperTLatex() {
		static const std::pair<const char*, std::string> rules[] {
			{"\033[0m", "}" }, // normal
			{"\033[0;30m", Form("#color[%d]{", kBlack )},
			{"\033[0;31m", Form("#color[%d]{", kRed    + 2)},
			{"\033[0;32m", Form("#color[%d]{", kGreen  + 2)},
			{"\033[0;33m", Form("#color[%d]{", kYellow + 2)},
			{"\033[0;34m", Form("#color[%d]{", kBlue   + 2)},
			{"\033[0;35m", Form("#color[%d]{", kMagenta+ 2)},
			{"\033[0;36m", Form("#color[%d]{", kCyan   + 2)}
		};
		for(const auto& [raw, rep] : rules)
			PLatex::replace_all(__temporary, raw, rep.c_str());
	}
	inline static void replace_all(std::string& s, const char* sub, const char* rep) {
		if(!sub || !*sub) return;
		size_t pos = 0;
		
		while((pos = s.find(sub, pos)) != std::string::npos) {
			s.replace(pos, strlen(sub), rep);
			pos += strlen(rep);
		}
	}

private:
	template <typename T>
	static u32 TextCount(const T& x) {
		if constexpr(mnd::type_traits::is_text_sequence_v<T>) {
			return static_cast<u32>(x.size());
		} else {
			return 1;
		}
	}
	
	/* Phew, why are humans still using that god-awful `const char*` API..? */
};

namespace mnd::hist {

inline double lo_y(TH2D* h2, double r=0) {
	if(r > 1 || r <= 0)
		throw std::runtime_error("lo_y::second arg must be <0, 1]");
	return  (1-r)/2 * h2->GetYaxis()->GetXmax() + (1+r)/2 * h2->GetYaxis()->GetXmin();
}
inline double hi_y(TH2D* h2, double r=0) {
	if(r > 1 || r <= 0)
		throw std::runtime_error("hi_y::second arg must be <0, 1]");
	return  (1+r)/2 * h2->GetYaxis()->GetXmax() + (1-r)/2 * h2->GetYaxis()->GetXmin();
}
inline double lo_x(TH2D* h2, double r=0) {
	if(r > 1 || r <= 0)
		throw std::runtime_error("lo_x::second arg must be <0, 1]");
	return  (1-r)/2 * h2->GetXaxis()->GetXmax() + (1+r)/2 * h2->GetXaxis()->GetXmin();
}
inline double hi_x(TH2D* h2, double r=0) {
	if(r > 1 || r <= 0)
		throw std::runtime_error("hi_x::second arg must be <0, 1]");
	return  (1+r)/2 * h2->GetXaxis()->GetXmax() + (1-r)/2 * h2->GetXaxis()->GetXmin();
}

inline double lo_y(TH2P* h2, double r=0) { return lo_y(&h2->h, r); };
inline double hi_y(TH2P* h2, double r=0) { return hi_y(&h2->h, r); };
inline double lo_x(TH2P* h2, double r=0) { return lo_x(&h2->h, r); };
inline double hi_x(TH2P* h2, double r=0) { return hi_x(&h2->h, r); };

[[nodiscard ]]
inline TLine* vline(TH2D* h2, double x, double r = 0) {
	TLine* line = new TLine( x, lo_y(h2,r), x, hi_y(h2,r) );
	line->SetLineColor(kBlack);
	line->SetLineStyle(3);
	line->SetLineWidth(6);
	return line;
}
[[nodiscard ]] inline TLine* vline(TH2P* h2, double x, double r = 0) {
	return vline(&h2->h, x, r);
}

} // namespace mnd::hist

class TGraph;
class TGraphErrors;

namespace mnd::plot {

using mnd::col::RGBA;

enum class HistMode {
	stairs,
	errors,
	points,
};
enum class Hist2DMode {
	mesh,
	image,
	contour,
};
enum class GraphMode {
	plot,
	scatter,
	scatterplot,
};

struct HistStyle {
	Option<std::string> label_;
	Option<double>      line_width_;
	Option<std::string> line_style_;
	Option<std::string> marker_;
	Option<RGBA>        line_color_;
	Option<RGBA>        fill_color_;
	HistMode mode_ = HistMode::stairs;

	bool do_fill = false;

	auto label(std::string ) && -> HistStyle;
	auto line_width(double ) && -> HistStyle;
	auto line_style(std::string ) && -> HistStyle;
	auto marker(std::string ) && -> HistStyle;
	auto fill(bool = true) && -> HistStyle;
	auto facecolor(RGBA ) && -> HistStyle;
	auto edgecolor(RGBA ) && -> HistStyle;

	auto stairs() && -> HistStyle;
	auto errors() && -> HistStyle;
	auto points() && -> HistStyle;
};

struct Hist2DStyle {
	Option<std::string> label_;
	bool colorbar_ = true;
	Hist2DMode mode_ = Hist2DMode::mesh;

	auto label(std::string ) && -> Hist2DStyle;
	auto colorbar(bool = true) && -> Hist2DStyle;

	auto mesh() && -> Hist2DStyle;
	auto image() && -> Hist2DStyle;
	auto contour() && -> Hist2DStyle;
};

struct GraphStyle {
	Option<std::string> label_;
	Option<double> line_width_;
	Option<std::string> line_style_;
	Option<std::string> marker_;
	Option<double> marker_size_;
	Option<RGBA> color_;
	GraphMode mode_ = GraphMode::plot;

	auto label(std::string ) && -> GraphStyle;
	auto line_width(double ) && -> GraphStyle;
	auto line_style(std::string ) && -> GraphStyle;
	auto marker(std::string ) && -> GraphStyle;
	auto marker_size(double ) && -> GraphStyle;

	auto plot() && -> GraphStyle;
	auto scatter() && -> GraphStyle;
	auto scatterplot() && -> GraphStyle;
};

struct Hist1DData {
	std::vector<double> edges;
	std::vector<double> values;
	std::vector<double> errors;

	HistStyle style;
};

struct Hist2DData {
	std::vector<double> x_edges;
	std::vector<double> y_edges;

	// row-major:
	// values[iy * nx + ix]
	std::vector<double> values;

	std::size_t nx = 0;
	std::size_t ny = 0;

	Hist2DStyle style;
};

struct GraphData {
	std::vector<double> x;
	std::vector<double> y;

	std::vector<double> xerr;
	std::vector<double> yerr;

	GraphStyle style;
};

using Drawable = std::variant<
    Hist1DData,
    Hist2DData,
    GraphData
>;

struct FigureStyle {
	std::string xlabel_;
	std::string ylabel_;
	std::string title_;
	
	Option<std::pair<u32, u32>> figsize_;
	Option<double> save_dpi_;

	Option<std::pair<double, double>> xlim_;
	Option<std::pair<double, double>> ylim_;
	bool hide_right_and_top_spline_ = true;

	bool logx_ = false;
	bool logy_ = false;
	bool logz_ = false;
	bool grid_ = false;
	bool legend_ = false;

	auto xlabel(std::string ) && -> FigureStyle;
	auto xlabel(const TObject* ) && -> FigureStyle;
	auto ylabel(std::string ) && -> FigureStyle;
	auto ylabel(const TObject* ) && -> FigureStyle;
	auto title(std::string ) && -> FigureStyle;
	auto title(const TObject* ) && -> FigureStyle;
	auto figsize(double , double ) && -> FigureStyle;
	auto save_dpi(double ) && -> FigureStyle;

	auto xlim(double , double ) && -> FigureStyle;
	auto ylim(double , double ) && -> FigureStyle;

	auto logx(bool = true) && -> FigureStyle;
	auto logy(bool = true) && -> FigureStyle;
	auto logz(bool = true) && -> FigureStyle;
	auto grid(bool = true) && -> FigureStyle;
	auto enable_right_top_spline(bool = true) && -> FigureStyle;
	auto legend(bool = true) && -> FigureStyle;
};

struct Figure {
	explicit Figure(FigureStyle style = {})
		: style_(std::move(style)) {}

	auto plot(const TH1& , HistStyle = {}) && -> Figure;
	auto plot(const TH2& , Hist2DStyle = {}) && -> Figure;
	auto plot(const TGraph& , GraphStyle = {}) && -> Figure;
	auto plot(const TGraphErrors& , GraphStyle = {}) && -> Figure;

	auto save(const std::filesystem::path& ) const -> void;

private:
	struct Default {
		std::string xlabel, ylabel, title;
		void from(const TObject* );
	};
	Default default_;
	FigureStyle style_;
	std::vector<Drawable> objects_;
};

} // namespace mnd::plot

namespace mnd::python {

/* Poke the embedded Python interpreter. */
void poke(bool verbose = false);

} // namespace mnd::python

template<TH2P::EOrientation_ o = TH2P::X>
class ZoomableTGaxis final : public TGaxis {
	TF1 forward_;

public:
	ZoomableTGaxis(
		const char* mapping_name,
		std::function<double(double)>&& forward, // x'= f(x) , lower x  → upper x'
		double domain_min, double domain_max,
		const char* tf1_label = "_t_axis_inv_",
		int divisions = 510,
		Option_t* chopt = "",
		Double_t gridlength = 0
	) :
		TGaxis(0,0,1,0, mapping_name, divisions, chopt, gridlength),
		forward_(
			tf1_label,
			[f = std::move(forward)](double* x, double*) -> double {
				return f(*x);
			},
			domain_min, domain_max, 0
		)
	{
		forward_.AddToGlobalList(false);
	}

	void Paint(Option_t* option = "") override {
		if(!gPad)
			return;
		
		double xmin, xmax, ytop, a, b;
		if constexpr(o == TH2P::X) {
			xmin = gPad->GetUxmin();
			xmax = gPad->GetUxmax();
			ytop = gPad->GetUymax();

			TGaxis::SetX1(xmin);
			TGaxis::SetX2(xmax);
			TGaxis::SetY1(ytop);
			TGaxis::SetY2(ytop);
		} else {
			xmin = gPad->GetUymin();
			xmax = gPad->GetUymax();
			ytop = right_axis_position_ratio
				*(gPad->GetUxmax() - gPad->GetUxmin())
				+ gPad->GetUxmin();

			TGaxis::SetY1(xmin);
			TGaxis::SetY2(xmax);
			TGaxis::SetX1(ytop);
			TGaxis::SetX2(ytop);
		}

		a = forward_.Eval(xmin);
		b = forward_.Eval(xmax);

		TGaxis::SetWmin(std::min(a, b));
		TGaxis::SetWmax(std::max(a, b));

		TGaxis::Paint(option);
	}

public:
	static constexpr double right_axis_position_ratio = 0.91;
};

extern template class ZoomableTGaxis<TH2P::X>;
extern template class ZoomableTGaxis<TH2P::Y>;
