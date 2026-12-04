/* pybind11 stuff must be first to be included. */
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <pybind11/numpy.h>
#include <pybind11/embed.h>
#include <pybind11/pytypes.h>
#include <sstream>
#include <stdexcept>
#include <csignal>
#include <limits>
#include <memory>
#include <string>
#include <charconv>

#include "util/PrettyHisto.h"
#include "util/FromChars.h"
#include "util/Iterator.hxx"
#include "util/TextUtils.h"
#include "monad/accessories/formatting.hxx"
#include "RtypesCore.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TMath.h"
#include "TString.h"
#include <TVirtualPad.h>
#include "TROOT.h"

/* First histogramming API that we left undefined.. */
std::mutex mnd::hist::TH1B::g_lock {};

#define APPEND_TO_TITLE_IMPL(THXP) \
void THXP::AppendToTitle(std::string_view v) { \
	auto current_title = std::string{ h.GetTitle() }; \
	if(current_title.empty()) { \
		h.SetTitle( std::string(v).c_str() ); \
		return; \
	} \
	/* Current title can end with a comment: \
	 * (text) \
	 * Means strip out the last bracket, paste in the text and add \
	 * back the bracket */ \
	\
	switch(current_title.back()) { \
		case ')': { \
			current_title.pop_back(); \
			current_title += std::string{' '} + std::string{v} + std::string{')'}; \
			break; \
		} \
		default: { \
			current_title += std::string{' '} + std::string{v}; \
		} \
	} \
	h.SetTitle( current_title.c_str() ); \
}
APPEND_TO_TITLE_IMPL(TH1P);
APPEND_TO_TITLE_IMPL(TH2P);

template<TH2P::EOrientation_ o>
static void append_axis_title_(TH1& h, std::string_view v) {
	auto title = std::string{ h.GetXaxis()->GetTitle() };
	title += std::string{v};
	h.GetXaxis()->SetTitle(title.c_str());
}

void TH1P::AppendToAxisTitle(std::string_view v) {
	append_axis_title_<TH2P::X>(h,v);
}
template<>
void TH2P::AppendToAxisTitle<TH2P::X>(std::string_view v) {
	append_axis_title_<TH2P::X>(h,v);
}
template<>
void TH2P::AppendToAxisTitle<TH2P::Y>(std::string_view v) {
	append_axis_title_<TH2P::Y>(h,v);
}

/* This part is so hacked. There must be a nicer way, not to abuse
 * const cast haha. */
TH1P::TH1P(const TH1P& rhs) {
	this->_parent = &const_cast<TH1P&>(rhs);
	h = rhs.h;
	h.SetDirectory(nullptr);
	h.Reset();
}
TH1P& TH1P::operator=(const TH1P& rhs) {
	this->_parent = &const_cast<TH1P&>(rhs);
	h = rhs.h;
	h.SetDirectory(nullptr);
	h.Reset();
	return *this;
}
TH1P::~TH1P() {
	/* If parent exists then TH1::Add all of its contents to it. */
	if(_parent) {
		TH1P* parent_dc = dynamic_cast<TH1P*>(_parent);
		/* Can't throw an exception in dtor. Dangerous stuff.
		 * Just terminate the entire universe in this case. */
		if(!parent_dc) {
			/* Requires sanitising usually, since this is called at the end of the stack frame, in
			 * possibly multithreaded context. Either way, it's a hard runtime error and shouldn't ever be recoverable */
			fmt::println(stderr,
				"Calling destructor on TH1P '{}' (title: '{}')'s copied object, but it's parent exists and isn't downcastable? "
				"Something is very wrong..", h.GetName(), h.GetTitle()
			);
			std::abort();
		}
		auto lock = std::lock_guard{TH1B::g_lock};
		parent_dc->h.Add( &this->h );
	}
}
TH2P::TH2P(const TH2P& rhs) {
	this->_parent = &const_cast<TH2P&>(rhs);
	h = rhs.h;
	h.SetDirectory(nullptr);
	h.Reset();
}
TH2P& TH2P::operator=(const TH2P& rhs) {
	this->_parent = &const_cast<TH2P&>(rhs);
	h = rhs.h;
	h.SetDirectory(nullptr);
	h.Reset();
	return *this;
}
TH2P::~TH2P() {
	if(_parent) {
		TH2P* parent_dc = dynamic_cast<TH2P*>(_parent);
		if(!parent_dc) {
			fmt::println(stderr,
				"Calling destructor on TH2P '{}' (title: '{}')'s copied object, but it's parent exists and isn't downcastable? "
				"Something is very wrong..", h.GetName(), h.GetTitle()
			);
			std::abort();
		}
		auto lock = std::lock_guard{TH1B::g_lock};
		parent_dc->h.Add( &this->h );
	}
}

template class ZoomableTGaxis<TH2P::X>;
template class ZoomableTGaxis<TH2P::Y>;

mnd::style::UpperAxis mnd::style::UpperAxis::from(
	const mnd::style::Map& info
) {
	typename std::remove_reference_t<decltype(info)>::const_iterator it;
	const auto end = info.end();

	mnd::style::UpperAxis value {};
	if(it = info.find("option"); it != end) {
		value.option = Some{it->second};
	}
	if(it = info.find("tick_size"); it != end) {
		value.tick_size = Some{
			mnd::stof<f32>(it->second).unwrap_with([&] {
				return fmt::format("Invalid parse for '{}' key to f32. Got '{}'",
					it->first, it->second);
			})
		};
	}
	if(it = info.find("n_divisions"); it != end) {
		value.n_divisions = Some{
			mnd::stoi(it->second)
				.or_else([&]() -> mnd::Option<i32> {
					const auto parts = mnd::split_view(it->second, ',');
					if(parts.size() != 2 && parts.size() != 3)
						return mnd::None;

					auto parse_count = [](auto pos) -> i32 {
						return mnd::stoi(mnd::trim(*pos))
							.filter([](i32 n) { return n >= 0 && n <= 99; })
							.unwrap_with([&] {
								return fmt::format("Invalid n_divisions count '{}'. Expected an integer from 0 to 99.", *pos);
							});
					};

					auto counts = mnd::iter(parts);
					const i32 n_major     = counts.next().map(parse_count).unwrap();
					const i32 n_semimajor = counts.next().map(parse_count).unwrap();
					const i32 n_minor     = counts.next().map(parse_count).value_or(0);
					return mnd::Some{n_major + 100*n_semimajor + 10000*n_minor};
				})
				.unwrap_with([&] {
					return fmt::format("Invalid n_divisions '{}'. Expected a ROOT division code or two or three comma-separated counts.",
						it->second);
				})
		};
	}
	if(it = info.find("line_width"); it != end) {
		value.line_width = Some{
			mnd::stoi(it->second).unwrap_with([&] {
				return fmt::format("Invalid parse for '{}' key to i32. Got '{}'",
					it->first, it->second);
			})
		};
	}
	return value;
}


mnd::style::Line mnd::style::Line::from(const mnd::style::Map& info) {
	auto parse_float = [&](const char* key) -> mnd::Option<f32> {
		const auto it = info.find(key);
		if(it == info.end())
			return mnd::None;

		return Some{mnd::stof<f32>(it->second).unwrap_with([&] {
			return fmt::format("Invalid line '{}' value '{}'. Expected a number.", key, it->second);
		})};
	};

	auto parse_rgba = [&](const char* key) -> mnd::Option<col::RGBA> {
		const auto it = info.find(key);
		if(it == info.end())
			return mnd::None;

		std::istringstream input{it->second};
		col::RGBA color;
		if(!(input >> color) || !(input >> std::ws).eof())
			throw std::invalid_argument(fmt::format("Invalid line '{}' color '{}'.", key, it->second));

		return Some{color};
	};

	Line value {};
	value.line_width = parse_float("line_width");
	value.line_color = parse_rgba("line_color");
	value.text_color = parse_rgba("text_color");
	value.text_loc = parse_float("text_loc");
	value.text_sep = parse_float("text_sep");
	value.x0 = parse_float("x0");
	value.y0 = parse_float("y0");
	value.angle = parse_float("angle");
	value.length = parse_float("length");

	if(const auto it = info.find("line_style"); it != info.end()) {
		value.line_style = Some{mnd::stoi(it->second).unwrap_with([&] {
			return fmt::format("Invalid line_style '{}'. Expected an integer.", it->second);
		})};
	}
	if(const auto it = info.find("text"); it != info.end())
		value.text = Some{it->second};
	if(const auto it = info.find("text_position"); it != info.end()) {
		if(it->second == "bottom")
			value.text_position = Position::bottom;
		else if(it->second != "top")
			throw std::invalid_argument(fmt::format("Invalid text_position '{}'. Expected top or bottom.", it->second));
	}

	return value;
}

namespace {

class FrameLine : public TLine {
public:
	using TLine::TLine;

	void Paint(Option_t* option) override {
		if(auto* pad = gPad) {
			const bool clip_frame = pad->TestBit(TGraph::kClipFrame);
			pad->SetBit(TGraph::kClipFrame);
			TLine::Paint(option);
			pad->SetBit(TGraph::kClipFrame, clip_frame);
		}
	}
};

} // namespace

static TLine* draw_line_(TH1& h, const mnd::style::Line& style) {
	auto* pad = gPad;
	if(!pad || !pad->GetListOfPrimitives()->FindObject(&h))
		throw std::logic_error("Draw the histogram in the active pad before calling DrawLine.");

	pad->Update();
	const double xmin = pad->GetUxmin(), xmax = pad->GetUxmax();
	const double ymin = pad->GetUymin(), ymax = pad->GetUymax();
	const double frame_w = pad->XtoAbsPixel(xmax) - pad->XtoAbsPixel(xmin);
	const double frame_h = pad->YtoAbsPixel(ymin) - pad->YtoAbsPixel(ymax);
	if(!(frame_w > 0 && frame_h > 0))
		throw std::logic_error("DrawLine requires a nonempty histogram frame.");

	const double angle = style.angle.value_or(90.f);
	if(!(angle >= 0 && angle < 180))
		throw std::invalid_argument("DrawLine angle must be in [0, 180) degrees.");
	if(style.length.is_some() && (!std::isfinite(*style.length) || *style.length <= 0))
		throw std::invalid_argument("DrawLine length must be finite and positive.");
	if(style.line_width.is_some() && (!(*style.line_width >= 0) ||
			*style.line_width > std::numeric_limits<Width_t>::max()))
		throw std::invalid_argument("DrawLine line_width is outside the ROOT width range.");
	if(style.line_style.is_some() && (*style.line_style < 1 ||
			*style.line_style > std::numeric_limits<Style_t>::max()))
		throw std::invalid_argument("DrawLine line_style is outside the ROOT style range.");

	auto origin = [](const mnd::Option<f32>& coord, double fallback, bool log_axis) {
		if(coord.is_none())
			return fallback;
		if(!std::isfinite(*coord) || (log_axis && *coord <= 0))
			throw std::invalid_argument("DrawLine coordinates must be finite and positive on logarithmic axes.");
		return log_axis ? std::log10(static_cast<double>(*coord)) : static_cast<double>(*coord);
	};

	// One unit of length is the displayed frame height, independent of the axis units.
	const double x_scale = (xmax - xmin) * frame_h / frame_w;
	const double y_scale = ymax - ymin;
	const double radians = angle * TMath::DegToRad();
	const double sine = std::sin(radians), cosine = angle == 90 ? 0 : std::cos(radians);
	const double dx = x_scale * cosine, dy = y_scale * sine;
	const double x0 = origin(style.x0, xmin, pad->GetLogx());
	const double y0 = origin(style.y0, ymin, pad->GetLogy());
	const double inf = std::numeric_limits<double>::infinity();
	const double x_limit = dx == 0 ? inf : ((dx > 0 ? xmax : xmin) - x0) / dx;
	const double y_limit = dy == 0 ? inf : (ymax - y0) / dy;
	const double length = std::min({x_limit, y_limit, style.length.is_some() ? *style.length : inf});
	if(length <= 0)
		return nullptr;

	double x[] = {x0, x0 + length*dx};
	double y[] = {y0, y0 + length*dy};
	if(pad->Clip(x, y, xmin, ymin, xmax, ymax) == 2 || (x[0] == x[1] && y[0] == y[1]))
		return nullptr;

	auto line = std::make_unique<FrameLine>(pad->PadtoX(x[0]), pad->PadtoY(y[0]), pad->PadtoX(x[1]), pad->PadtoY(y[1]));
	if(style.line_color.is_some())
		line->SetLineColorAlpha(style.line_color->GetColorCode(), style.line_color->a);
	else
		line->SetLineColor(kBlack);
	if(style.line_width.is_some())
		line->SetLineWidth(static_cast<Width_t>(std::lround(*style.line_width)));
	if(style.line_style.is_some())
		line->SetLineStyle(static_cast<Style_t>(*style.line_style));

	std::unique_ptr<TLatex> label;
	if(style.text.is_some() && !style.text->empty()) {
		const double loc = style.text_loc.value_or(0.5f);
		const double sep = style.text_sep.value_or(0.012f);
		if(!(loc >= 0 && loc <= 1) || !std::isfinite(sep) || sep < 0)
			throw std::invalid_argument("DrawLine text_loc must be in [0, 1] and text_sep must be finite and nonnegative.");

		const bool top = style.text_position == mnd::style::Line::Position::top;
		const double offset = top ? sep : -sep;
		const double label_x = x[0] + loc*(x[1] - x[0]) - offset*x_scale*sine;
		const double label_y = y[0] + loc*(y[1] - y[0]) + offset*y_scale*cosine;
		label = std::make_unique<TLatex>(pad->PadtoX(label_x), pad->PadtoY(label_y), style.text->c_str());
		if(style.text_color.is_some())
			label->SetTextColorAlpha(style.text_color->GetColorCode(), style.text_color->a);
		else
			label->SetTextColor(kBlack);
		label->SetTextAngle(angle > 90 ? angle - 180 : angle);
		label->SetTextAlign(top == (angle <= 90) ? 21 : 23);
	}

	// HIST suppresses the histogram's function list when painting.
	const bool draw_on_pad = TString(h.GetDrawOption()).Contains("HIST", TString::kIgnoreCase);
	auto* functions = h.GetListOfFunctions();
	functions->Add(line.get());
	auto* result = line.release();
	if(draw_on_pad)
		pad->Add(result);
	if(label) {
		functions->Add(label.get());
		auto* annotation = label.release();
		if(draw_on_pad)
			pad->Add(annotation);
	}
	pad->Modified();
	return result;
}

TLine* TH1P::DrawLine(const mnd::style::Line& style) {
	return draw_line_(h, style);
}

TLine* TH2P::DrawLine(const mnd::style::Line& style) {
	return draw_line_(h, style);
}

template<TH2P::EOrientation_ o>
static void draw_base_(
	TH1& h,
	std::function<double(double)>&& fwd,  // x'= f(x) , lower x  → upper x'
	std::function<double(double)>&& bck,  // x = g(x'), upper x' → lower x
	const char* top_title,
	Option_t* options,
	const mnd::style::UpperAxis& style
) {
	constexpr double right_axis_position_ratio = 0.91;
	constexpr double margin_offset_top   = 0.15;
	constexpr double margin_offset_right = 0.15;
	const char* label_ = "";
	if constexpr(o == TH2P::X) {
		label_ = "x";
	} else {
		label_ = "y";
	}
	const std::string tf1_label_inv = std::string{Form("_t_axis_%s_inv_%s", label_, h.GetName())};
	const std::string tf1_label_fwd = std::string{Form("_t_axis_%s_fwd_%s", label_, h.GetName())};

	if(h.GetListOfFunctions()->FindObject(tf1_label_inv.c_str()) != nullptr ||
	   h.GetListOfFunctions()->FindObject(tf1_label_inv.c_str()) != nullptr)
		throw std::runtime_error( Form("THXP::Draw(<func>, <func>, ...): object with the name '%s' or '%s' "
			"already found. Not allowed to redraw a same histogram with this call.", 
				tf1_label_inv.c_str(), tf1_label_fwd.c_str()));

	const bool already_drawn =
		gPad && gPad->GetListOfPrimitives()->FindObject(&h);

	if(!already_drawn)
		h.Draw(options); // will force gPad object now.
	
	gPad->SetGrid();

	if constexpr(o == TH2P::X) {
		gPad->SetTopMargin(margin_offset_top);
	} else {
		gPad->SetRightMargin(margin_offset_right);
	}
	gPad->Modified();
	gPad->Update();

	double xmin, xmax, ytop;
	
	if constexpr(o == TH2P::X) {
		xmin = gPad->GetUxmin();
		xmax = gPad->GetUxmax();
		ytop = gPad->GetUymax();
	} else { // o == TH2P::Y
		xmin = gPad->GetUymin();
		xmax = gPad->GetUymax();
		ytop = right_axis_position_ratio
			*(gPad->GetUxmax() - gPad->GetUxmin())
			+ gPad->GetUxmin();
	}
	const double fmin_ = fwd(xmin), fmax_ = fwd(xmax);
	const double xprime_min = std::min(fmin_, fmax_);
	const double xprime_max = std::max(fmin_, fmax_);

	/* Function input is the TOP-axis value; output is the original x.
	 * So: x = g(x') , aka the `bck` function. */
	auto* mapping = new TF1(
		tf1_label_inv.c_str(),
		[f = std::move(bck)](double *xprime, double* _) -> double {
			(void)_;
			return f(*xprime);
		},
		xprime_min, xprime_max, 0
	);
	mapping->SetBit(TF1::kNotDraw);
	mapping->AddToGlobalList(true);
	mapping->SetNpx(10000);
	h.GetListOfFunctions()->Add(mapping);

	auto chopt = style.option.value_or((o == TH2P::X) ? "-" : "+L");
	// ROOT only uses SetTickSize when the axis option includes S.
	if(style.tick_size.is_some() && chopt.find('S') == std::string::npos)
		chopt += 'S';
	auto* top = new ZoomableTGaxis<o>(
		mapping->GetName(),
		std::move(fwd),
		xmin, xmax,
		tf1_label_fwd.c_str(),
		style.n_divisions.value_or(50510), chopt.c_str()
	);

	if(style.tick_size.is_some())
		top->SetTickSize(*style.tick_size);
	if(style.line_width.is_some())
		top->SetLineWidth(*style.line_width);

	top->SetTitle(top_title);
	
	const TAxis* axis; // current stable referent axis
	if constexpr(o == TH2P::X) {
		axis = h.GetXaxis();
	} else {
		axis = h.GetYaxis();
	}
	top->SetLabelFont(axis->GetLabelFont());
	top->SetTitleFont(axis->GetTitleFont());
	top->SetLabelSize(axis->GetLabelSize());
	top->SetTitleSize(axis->GetTitleSize());
	if constexpr(o == TH2P::X) {
		top->SetLabelOffset(0.0);
		top->SetTitleOffset(1.35);
	} else {
		top->SetTitleOffset(0.5);
	}
	
	top->Draw();
	gPad->SetGrid();
	gPad->Modified();
	gPad->Update();
};

void TH1P::Draw(
	std::function<double(double)> fwd, // x'= f(x) , lower x  → upper x'
	std::function<double(double)> bck, // x = g(x'), upper x' → lower x
	const char* top_title,
	Option_t* options,
	mnd::style::UpperAxis style
) {
	draw_base_<TH2P::X>(h, std::move(fwd), std::move(bck), top_title, options, style);
}

template<>
void TH2P::Draw<TH2P::X>(
	std::function<double(double)> fwd, // x'= f(x) , lower x  → upper x'
	std::function<double(double)> bck, // x = g(x'), upper x' → lower x
	const char* top_title,
	Option_t* options,
	mnd::style::UpperAxis style
) {
	draw_base_<TH2P::X>(h, std::move(fwd), std::move(bck), top_title, options, style);
}
template<>
void TH2P::Draw<TH2P::Y>(
	std::function<double(double)> fwd, // x'= f(x) , lower x  → upper x'
	std::function<double(double)> bck, // x = g(x'), upper x' → lower x
	const char* top_title,
	Option_t* options,
	mnd::style::UpperAxis style
) {
	draw_base_<TH2P::Y>(h, std::move(fwd), std::move(bck), top_title, options, style);
}

namespace py = pybind11;
using namespace pybind11::literals;

namespace {

/* explicit scoped_interpreter(
 *   bool init_signal_handlers = true,
 *   int argc = 0,
 *   const char* const* argv = nullptr,
 *   bool add_program_dir_to_path = true
 * );
 * But even with this API, somehow signal handler gets remapped to a custom handler within
 * CPython... This was a fucking nightmare to debug.
 * Usually we're a normal C++/ROOT process and Python isn't
 * initialized yet. But don't try to initialize it twice if
 * somebody else already embedded CPython. */
struct PythonRuntime {
	std::optional<py::scoped_interpreter> owned;

	PythonRuntime() {
		if(!Py_IsInitialized())
			owned.emplace(false);

		py::gil_scoped_acquire gil;

		auto matplotlib = py::module_::import("matplotlib");

		/* No GUI required. Must happen before importing pyplot. */
		matplotlib.attr("use")("Agg");
		
		py::module_::import("matplotlib.pyplot");

		PyOS_setsig(SIGINT, SIG_DFL); // hehehehehehe losing my mind
	}
};

void ensure_python() {
	static PythonRuntime runtime;
}

} // namespace {anonymous}

void mnd::python::poke(bool verbose) {
	ensure_python();

	py::gil_scoped_acquire gil;

	try {
		auto sys = py::module_::import("sys");
		auto np  = py::module_::import("numpy");
		auto mpl = py::module_::import("matplotlib");
		mpl.attr("use")("Agg");
		auto plt = py::module_::import("matplotlib.pyplot");

		PyOS_setsig(SIGINT, SIG_DFL);

		// Force a minimal matplotlib object
		auto result = plt.attr("subplots")().cast<py::tuple>();
		py::object fig = result[0];

		plt.attr("close")(fig);

		if(verbose) {
			std::cout
				<< "[PYTHON]: OK, executable='"
				<< py::str(sys.attr("executable")).cast<std::string>()
				<< "', numpy='"
				<< py::str(np.attr("__version__")).cast<std::string>()
				<< "', matplotlib='"
				<< py::str(mpl.attr("__version__")).cast<std::string>()
				<< "'\n";
		}
	} catch(py::error_already_set const& e) {
		throw std::runtime_error(
			std::string{"Python/matplotlib environment not usable:\n"} + e.what()
		);
	}
}

std::string mnd::col::ansi_rgb(u8 r, u8 g, u8 b) {
	return "\x1b[38;2;" +
		std::to_string(r) + ";" +
		std::to_string(g) + ";" +
		std::to_string(b) + "m";
}

mnd::col::RGBA::RGBA(Color_t root_color) {
	auto* c = gROOT->GetColor(root_color);
	if(!c) return;

	r = c->GetRed();
	g = c->GetGreen();
	b = c->GetBlue();
	a = c->GetAlpha();
}

Color_t mnd::col::RGBA::hex_to_col(u32 val) noexcept {
	Float_t b = (val & 0xff) / MAX_V; val >>= 8;
	Float_t g = (val & 0xff) / MAX_V; val >>= 8;
	Float_t r = (val & 0xff) / MAX_V; val >>= 8;
	return TColor::GetColor(r,g,b);
}

u32 mnd::col::RGBA::pack() const noexcept {
	/* Assume it's not a NAN hehe. */
	auto to_byte = [](double x) -> u32 {
		x = std::clamp(x, 0.0, 1.0);
		return static_cast<u32>(x * MAX_V + 0.5);
	};
	auto r_ = to_byte(r);
	auto g_ = to_byte(g);
	auto b_ = to_byte(b);
	auto a_ = to_byte(a);

	return ((~a_ & 0xff) << 24)
	     | (( r_ & 0xff) << 16)
	     | (( g_ & 0xff) <<  8)
	     |  ( b_ & 0xff);
}

Int_t mnd::col::RGBA::GetColorCode() const {
	return TColor::GetColor(
		static_cast<Float_t>(r),
		static_cast<Float_t>(g),
		static_cast<Float_t>(b)
	);
}

void mnd::col::RGBA::ApplyFill(TH1* h) const {
	Int_t idx = this->GetColorCode();
	
	/* Sometimes setting alpha doesn't work. The transparency is implicitly enabled through
	 * $ROOTSYS/etc/system.rootrc
	 * OpenGL.CanvasPreferGL = 1
	 * , if it is 0, then alpha will always be total (1.0). */
	h->SetFillColorAlpha(idx, a);
}

static bool parse_packed_rgba(std::string_view input, u32& out) noexcept {
	if(input.size() >= 2 &&
		input[0] == '0' &&
		(input[1] == 'x' || input[1] == 'X'))
	{
		input.remove_prefix(2);
	}

	/* (TT)?RRGGBB */
	if(input.size() != 6 && input.size() != 8)
		return false;

	u32 value{};

	const auto* first = input.data();
	const auto* last  = input.data() + input.size();

	auto [ptr, ec] = std::from_chars(first, last, value, 16);

	if(ec != std::errc{} || ptr != last)
		return false;

	out = value;
	return true;
}

std::istream& mnd::col::operator>>(std::istream& in, RGBA& out) {
	std::string input;
	if(!(in >> input))
		return in;

	u32 packed;
	
	const auto comma = input.find(',');

	if(comma != std::string::npos) {
		const auto lhs = std::string_view{input}.substr(0, comma);
		const auto rhs = std::string_view{input}.substr(comma + 1);

		/* Match on the packed repr: `(0[xX])?(TT)?RRGGBB`. Note in this case,
		 * extra opacity after the comma will override optional opacity in the packed obj. */
		if(parse_packed_rgba(lhs, packed)) {
			RGBA color = RGBA::from_packed(packed);
			std::stringstream ss{std::string{rhs}};

			Opacity opacity;
			if(!(ss >> opacity) || ss.peek() != EOF) {
				in.setstate(std::ios::failbit);
				return in;
			}

			out = color + opacity;
			return in;
		}
	}

	/* Completely packed representation: `(0[xX])?(TT)?RRGGBB`. Must be hexadecimal. */
	if(parse_packed_rgba(input, packed)) {
		out = RGBA::from_packed(packed);
		return in;
	}
	
	/* Last possible representation, decimal: `r,g,b[,a]` */
	std::istringstream ss{ input };

	double r,g,b, a = 1.0;
	char sep;

	if(!(ss >> r)   ||
	   !(ss >> sep) || sep != ',' ||
	   !(ss >> g)   ||
	   !(ss >> sep) || sep != ',' ||
	   !(ss >> b))
	{
		in.setstate(std::ios::failbit);
		return in;
	}

	/* Optional opacity component. */
	if(ss.peek() != std::char_traits<char>::eof()) {
		if(!(ss >> sep) || sep != ',' || !(ss >> a)) {
			in.setstate(std::ios::failbit);
			return in;
		}
	}

	/* Reject trailing stuff which isn't a whitespace. */
	ss >> std::ws;
	if(!ss.eof()) {
		in.setstate(std::ios::failbit);
		return in;
	}

	out = RGBA{r, g, b, a};
	return in;
}

template<bool pretty>
std::ostream& mnd::col::operator<<(std::ostream& os, const RGBA& o) {
	const u32 packed = o.pack();
	
	u8 b = static_cast<u8>(packed & 0xff);
	u8 g = static_cast<u8>((packed >> 8) & 0xff);
	u8 r = static_cast<u8>((packed >> 16) & 0xff);

	os << ansi_rgb(r,g,b);
	
	if constexpr(pretty) {
		std::stringstream opacity {};
		if(o.a != 1.0) {
			int opacity_percentage = static_cast<int>(100*o.a + 0.5);
			opacity << '[' << opacity_percentage << "%]";
		}
		os << "col" << opacity.str();
	} else {
		os << "0x" << std::hex
		   << std::setw(8)
           << std::setfill('0')
		   << packed
		   << std::dec << std::setfill(' ');
	}

	os << "\033[0m";
	return os;
}
template std::ostream& mnd::col::operator<< <true >(std::ostream&, const mnd::col::RGBA& );
template std::ostream& mnd::col::operator<< <false>(std::ostream&, const mnd::col::RGBA& );

std::istream& mnd::col::operator>>(std::istream& in, mnd::col::Opacity& out) {
	double value;

	if(!(in >> value))
		return in;

	if(value < 0.0 || value > 1.0) {
		in.setstate(std::ios::failbit);
		return in;
	}

	out.value = value;
	return in;
}

namespace detail_ {
static constexpr u32 cols[] = {
	0xC41E3A, 0xA330C9, 0xFF7C0A, 0x33937F,
	0xAAD372, 0x3FC7EB, 0x00FF98, 0xF48CBA,
	0xFFF468, 0x0070DD, 0x8788EE, 0xC69B6D
};
static constexpr size_t Ncols = sizeof cols / sizeof *cols;
static std::atomic<std::size_t> n_col_curr {};

} // namespace detail_

Color_t mnd::col::Col(u32 i) {
	return RGBA::hex_to_col( detail_::cols[i % detail_::Ncols] );
}

mnd::col::RGBA mnd::col::next_col() {
	return RGBA::from_packed(
		detail_::cols[detail_::n_col_curr++ % detail_::Ncols]
	);
}
mnd::col::RGBA mnd::col::rand_col() {
	const u32 curr_col = /* 0,1,2, ..., Ncols-1 */
		(u32)detail_::n_col_curr.load(std::memory_order_relaxed) % detail_::Ncols;

	u32 x;

	/* Do not randomly draw the same color as before. */
	while(x = static_cast<u32>(rand()) % detail_::Ncols,
		x == curr_col) {}

	detail_::n_col_curr.store(x, std::memory_order_relaxed);
	return RGBA::from_packed( detail_::cols[x] );
}

using namespace mnd::plot;

static mnd::col::RGBA root_color(Color_t id) {
	auto* c = gROOT->GetColor(id);
	if(!c) return {0., 0., 0., 1.};

	return {
		c->GetRed(),
		c->GetGreen(),
		c->GetBlue(),
		c->GetAlpha()
	};
}

static std::string root_line_style(Style_t s) {
	switch(s) {
		case 1:  return "-";
		case 2:  return "--";
		case 3:  return ":";
		case 4:  return "-.";
		default: return "-";
	}
}

static std::string root_marker_style(Style_t s) {
	s = TAttMarker::GetMarkerStyleBase(s);

	switch(s) {
		/* Basic markers. */
		case 1:       return ".";   // dot
		case 2:       return "+";   // plus
		case 3:       return "*";   // star / asterisk
		case 4:       return "o";   // open circle
		case 5:       return "x";   // multiply
		case 6 ... 19:return ".";   // fixed/scalable dots

		/* Filled basic shapes. */
		case 20:      return "o";   // full circle
		case 21:      return "s";   // full square
		case 22:      return "^";   // full triangle up
		case 23:      return "v";   // full triangle down

		/* Open basic shapes.
		 *
		 * Shape is the same in matplotlib; whether it is open/filled
		 * should be handled separately using markerfacecolor.
		 */
		case 24:      return "o";   // open circle
		case 25:      return "s";   // open square
		case 26:      return "^";   // open triangle up
		case 27:      return "D";   // open diamond
		case 28:      return "+";   // open cross
		case 29:      return "*";   // full star
		case 30:      return "*";   // open star
		case 31:      return "*";   // asterisk
		case 32:      return "v";   // open triangle down
		case 33:      return "D";   // full diamond
		case 34:      return "P";   // full cross / filled plus

		/*
		 * ROOT's more exotic compound markers have no exact
		 * matplotlib shorthand equivalent. Pick the closest
		 * recognizable geometry.
		 */
		case 35:      return "X";   // open diamond cross
		case 36:      return "s";   // open diagonal square
		case 37:      return "^";   // open three triangles
		case 38:      return "8";   // octagon + cross
		case 39:      return "^";   // full three triangles
		case 40:      return "X";   // open four triangles X
		case 41:      return "X";   // full four triangles X
		case 42:      return "D";   // open double diamond
		case 43:      return "D";   // full double diamond
		case 44:      return "P";   // open four triangles +
		case 45:      return "P";   // full four triangles +
		case 46:      return "x";   // open cross X
		case 47:      return "X";   // full cross X
		case 48:      return "X";   // four squares X
		case 49:      return "P";   // four squares +

		default:      return ".";
	}
}

[[ maybe_unused ]]
static bool root_marker_is_open(Style_t s) {
	s = TAttMarker::GetMarkerStyleBase(s);

	switch(s) {
		case 4:
		case 24 ... 28:
		case 30:
		case 32:
		case 35 ... 38:
		case 40:
		case 42:
		case 44:
		case 46:
			return true;

		default:
			return false;
	}
}

static GraphStyle resolve_graph_style(
	const TGraph& g,
	GraphStyle style
) {
	style.label_       |= [&] { return g.GetTitle(); };
	style.line_width_  |= [&] { return 0.5 * g.GetLineWidth(); };
	style.line_style_  |= [&] { return root_line_style(g.GetLineStyle()); };
	style.marker_      |= [&] { return root_marker_style(g.GetMarkerStyle()); };
	style.marker_size_ |= [&] { return g.GetMarkerSize(); };
	style.color_       |= [&] { return root_color(g.GetLineColor()); };
	
	return style;
}

static auto rgba(const RGBA& c) -> py::tuple {
    return py::make_tuple(c.r, c.g, c.b, c.a);
}
static auto numpy_view(const std::vector<double>& v) -> py::array_t<double> {
    return py::array_t<double>(
        static_cast<py::ssize_t>(v.size()),
        v.data()
    );
}

[[ maybe_unused ]]
static auto numpy_view_2d(const Hist2DData& h) -> py::array_t<double> {
	return py::array_t<double>(
		{
			static_cast<py::ssize_t>(h.ny),
			static_cast<py::ssize_t>(h.nx)
		},
		{
			static_cast<py::ssize_t>(h.nx * sizeof(double)),
			static_cast<py::ssize_t>(sizeof(double))
		},
		h.values.data()
	);
}
auto bin_centers(const Hist1DData& h) -> std::vector<double> {
	std::vector<double> centers;
	centers.reserve(h.values.size());

	for(std::size_t i = 0; i < h.values.size(); ++i)
		centers.push_back(
			0.5 * (h.edges[i] + h.edges[i + 1])
		);

	return centers;
}

/* =============================================================== */

auto HistStyle::label(std::string s) && -> HistStyle {
	label_ = Some{std::move(s)};
	return std::move(*this);
}
auto HistStyle::line_width(double w) && -> HistStyle {
	line_width_ = Some{w};
	return std::move(*this);
}
auto HistStyle::line_style(std::string s) && -> HistStyle {
	line_style_ = Some{std::move(s)};
	return std::move(*this);
}
auto HistStyle::marker(std::string s) && -> HistStyle {
	marker_ = Some{std::move(s)};
	return std::move(*this);
}
auto HistStyle::stairs() && -> HistStyle {
	mode_ = HistMode::stairs;
	return std::move(*this);
}
auto HistStyle::errors() && -> HistStyle {
	mode_ = HistMode::errors;
	return std::move(*this);
}
auto HistStyle::points() && -> HistStyle {
	mode_ = HistMode::points;
	return std::move(*this);
}
auto HistStyle::fill(bool b) && -> HistStyle {
	do_fill = b;
	return std::move(*this);
}
auto HistStyle::facecolor(mnd::col::RGBA col) && -> HistStyle {
	fill_color_ = Some{std::move(col)};
	return std::move(*this);
}
auto HistStyle::edgecolor(mnd::col::RGBA col) && -> HistStyle {
	line_color_ = Some{std::move(col)};
	return std::move(*this);
}

auto Hist2DStyle::label(std::string s) && -> Hist2DStyle {
	label_ = Some{std::move(s)};
	return std::move(*this);
}
auto Hist2DStyle::colorbar(bool enabled) && -> Hist2DStyle {
	colorbar_ = enabled;
	return std::move(*this);
}
auto Hist2DStyle::mesh() && -> Hist2DStyle {
	mode_ = Hist2DMode::mesh;
	return std::move(*this);
}
auto Hist2DStyle::image() && -> Hist2DStyle {
	mode_ = Hist2DMode::image;
	return std::move(*this);
}
auto Hist2DStyle::contour() && -> Hist2DStyle {
	mode_ = Hist2DMode::contour;
	return std::move(*this);
}

/* =============================================================== */

auto GraphStyle::label(std::string s) && -> GraphStyle {
	label_ = Some{std::move(s)};
	return std::move(*this);
}
auto GraphStyle::line_width(double w) && -> GraphStyle {
	line_width_ = Some{w};
	return std::move(*this);
}
auto GraphStyle::line_style(std::string s) && -> GraphStyle {
	line_style_ = Some{std::move(s)};
	return std::move(*this);
}
auto GraphStyle::marker(std::string s) && -> GraphStyle {
	marker_ = Some{std::move(s)};
	return std::move(*this);
}
auto GraphStyle::marker_size(double w) && -> GraphStyle {
	marker_size_ = Some{w};
	return std::move(*this);
}
auto GraphStyle::plot() && -> GraphStyle {
	mode_ = GraphMode::plot;
	return std::move(*this);
}
auto GraphStyle::scatter() && -> GraphStyle {
	mode_ = GraphMode::scatter;
	return std::move(*this);
}
auto GraphStyle::scatterplot() && -> GraphStyle {
	mode_ = GraphMode::scatterplot;
	return std::move(*this);
}

/* =============================================================== */

auto Figure::plot(const TH1& h, HistStyle style) && -> Figure {
	Hist1DData out;

	const int n = h.GetNbinsX();

	out.edges.reserve(n + 1);
	out.values.reserve(n);
	out.errors.reserve(n);

	for(int i = 1; i <= n; ++i) {
		out.edges.push_back(
			h.GetXaxis()->GetBinLowEdge(i)
		);

		out.values.push_back(
			h.GetBinContent(i)
		);

		out.errors.push_back(
			h.GetBinError(i)
		);
	}

	out.edges.push_back(
		h.GetXaxis()->GetBinUpEdge(n)
	);


	style.label_      |= [&] { return h.GetTitle(); };
	style.line_width_ |= [&] { return h.GetLineWidth(); };
	style.line_style_ |= [&] { return root_line_style(h.GetLineStyle()); };
	style.marker_     |= [&] { return root_marker_style(h.GetMarkerStyle()); };
	style.line_color_ |= [&] { return root_color(h.GetLineColor()); };
	
	/* Passed-in style color takes priority */
	if(style.do_fill) {
		const bool has_fill = (h.GetFillStyle() != 0 && h.GetFillColor() != 0);

		/* Fallback case, in case facecolor attribute not supplied to the style. */
		if(has_fill and !style.fill_color_.is_some())
			style.fill_color_ = Some{root_color(h.GetFillColor())};
		
		/* In this case, just reject the fill request. */
		if(!style.fill_color_.is_some()) {
			fmt::println(stderr,
				"mnd::plot::Figure::plot(): requested `fill()` for (ROOT) hist: '{}' "
				" but facecolor not provided and also histogram isn't filled.", h.GetTitle());
			style.do_fill = false;
		}
	}

	if(objects_.empty())
		default_.from(&h);

	out.style = std::move(style);

	objects_.emplace_back( std::move(out) );
	return std::move(*this);
}

auto Figure::plot(const TH2& h, Hist2DStyle style) && -> Figure {
	Hist2DData out;

	const int nx = h.GetNbinsX();
	const int ny = h.GetNbinsY();

	out.nx = nx;
	out.ny = ny;

	out.x_edges.reserve(nx + 1);
	out.y_edges.reserve(ny + 1);
	out.values.reserve(nx * ny);

	for(int ix = 1; ix <= nx; ++ix)
		out.x_edges.push_back(
			h.GetXaxis()->GetBinLowEdge(ix)
		);

	out.x_edges.push_back(
		h.GetXaxis()->GetBinUpEdge(nx)
	);

	for(int iy = 1; iy <= ny; ++iy)
		out.y_edges.push_back(
			h.GetYaxis()->GetBinLowEdge(iy)
		);

	out.y_edges.push_back(
		h.GetYaxis()->GetBinUpEdge(ny)
	);

	for(int iy = 1; iy <= ny; ++iy)
		for(int ix = 1; ix <= nx; ++ix)
			out.values.push_back(
				h.GetBinContent(ix, iy)
			);

	style.label_ |= [&] { return h.GetTitle(); };

	if(objects_.empty())
		default_.from(&h);

	out.style = std::move(style);

	objects_.emplace_back(std::move(out));
	return std::move(*this);
}

auto Figure::plot(const TGraph& g, GraphStyle style) && -> Figure {
	GraphData out;

	const int n = g.GetN();

	out.x.assign(g.GetX(), g.GetX() + n);
	out.y.assign(g.GetY(), g.GetY() + n);

	if(objects_.empty())
		default_.from(&g);

	out.style = resolve_graph_style(g, std::move(style));

	objects_.emplace_back(std::move(out));
	return std::move(*this);
}

auto Figure::plot (
	const TGraphErrors& g,
	GraphStyle style
) && -> Figure {
	GraphData out;

	const int n = g.GetN();

	out.x.assign(g.GetX(), g.GetX() + n);
	out.y.assign(g.GetY(), g.GetY() + n);

	out.xerr.assign(g.GetEX(), g.GetEX() + n);
	out.yerr.assign(g.GetEY(), g.GetEY() + n);

	if(objects_.empty())
		default_.from(&g);

	out.style = resolve_graph_style(g, std::move(style));

	objects_.emplace_back(std::move(out));
	return std::move(*this);
}

auto FigureStyle::xlabel(std::string s) && -> FigureStyle {
	xlabel_ = std::move(s);
	return std::move(*this);
}
auto FigureStyle::xlabel(const TObject* obj) && -> FigureStyle {
	if(auto const* g = dynamic_cast<TGraph const*>(obj)) {
		xlabel_ = g->GetXaxis()->GetTitle();
	}
	else if(auto const* g = dynamic_cast<TH1 const*>(obj)) {
		xlabel_ = g->GetXaxis()->GetTitle();
	}
	else {
		fmt::println(stderr, "Figure::xlabel(const TObject*): passed [{}] obj, but expects something castable to TGraph/TH1",
			obj->ClassName());
	}
	return std::move(*this);
}
auto FigureStyle::ylabel(std::string s) && -> FigureStyle {
	ylabel_ = std::move(s);
	return std::move(*this);
}
auto FigureStyle::ylabel(const TObject* obj) && -> FigureStyle {
	if(auto const* g = dynamic_cast<TGraph const*>(obj)) {
		ylabel_ = g->GetYaxis()->GetTitle();
	}
	else if(auto const* g = dynamic_cast<TH1 const*>(obj)) {
		ylabel_ = g->GetYaxis()->GetTitle();
	}
	else {
		fmt::println(stderr, "FigureStyle::ylabel(const TObject*): passed [{}] obj, but expects something castable to TGraph/TH1",
			obj->ClassName());
	}
	return std::move(*this);
}

auto FigureStyle::title(std::string s) && -> FigureStyle {
	title_ = std::move(s);
	return std::move(*this);
}
auto FigureStyle::title(const TObject* obj) && -> FigureStyle {
	if(obj)
		title_ = obj->GetTitle();
	return std::move(*this);
}
auto FigureStyle::figsize(double x, double y) && -> FigureStyle {
	if(!std::isfinite(x) || x <= 0 || !std::isfinite(y) || y <= 0) {
		fmt::println(stderr, "FigureStyle::figsize(double,double): passed invalid ({:.2f},{:.2f}) values. Ignoring this request.",
			x,y);
	} else {
		figsize_ = Some{ std::pair<double,double>{x,y} };
	}
	return std::move(*this);
}
auto FigureStyle::save_dpi(double value) && -> FigureStyle {
	if(!std::isfinite(value) || value <= 0) {
		fmt::println(stderr, "FigureStyle::save_dpi(double): passed invalid ({:.2f}) value. Ignoring this request.",
			value);
	} else {
		save_dpi_ = Some{value};
	}
	return std::move(*this);
}

auto FigureStyle::xlim(double lo, double hi) && -> FigureStyle {
	xlim_ = Some{ std::pair<double,double>{lo, hi} };
	return std::move(*this);
}
auto FigureStyle::ylim(double lo, double hi) && -> FigureStyle {
	ylim_ = Some{ std::pair<double,double>{lo, hi}};
	return std::move(*this);
}
auto FigureStyle::logx(bool v) && -> FigureStyle {
	logx_ = v;
	return std::move(*this);
}
auto FigureStyle::logy(bool enabled) && -> FigureStyle {
	logy_ = enabled;
	return std::move(*this);
}
auto FigureStyle::logz(bool enabled) && -> FigureStyle {
	logz_ = enabled;
	return std::move(*this);
}
auto FigureStyle::grid(bool v) && -> FigureStyle {
	grid_ = v;
	return std::move(*this);
}
auto FigureStyle::enable_right_top_spline(bool v) && -> FigureStyle {
	hide_right_and_top_spline_ = !v;
	return std::move(*this);
}
auto FigureStyle::legend(bool enabled) && -> FigureStyle {
	legend_ = enabled;
	return std::move(*this);
}

/* Rendering of the Python objects. */
static auto make_stairs_kwargs(const HistStyle& style) -> py::dict {
	py::dict kwargs;

	if(style.label_.is_some() && !style.label_->empty())
		kwargs["label"] = *style.label_;

	if(style.line_width_.is_some())
		kwargs["linewidth"] = *style.line_width_;

	if(style.line_style_.is_some())
		kwargs["linestyle"] = *style.line_style_;

	if(style.line_color_.is_some()) {
		const auto& c = *style.line_color_;

		kwargs["edgecolor"] = py::make_tuple(
			c.r, c.g, c.b, c.a
		);
	}
	if(style.do_fill) {
		const auto& c = *style.fill_color_; // shouldn't throw!

		kwargs["facecolor"] = py::make_tuple(
			c.r, c.g, c.b, c.a
		);
		kwargs["fill"] = py::bool_(true);
	}

    return kwargs;
}

static auto make_line_kwargs(const HistStyle& style) -> py::dict {
	py::dict kwargs;

	if(style.label_.is_some() && !style.label_->empty())
		kwargs["label"] = *style.label_;

	if(style.line_width_.is_some())
		kwargs["linewidth"] = *style.line_width_;

	if(style.line_style_.is_some())
		kwargs["linestyle"] = *style.line_style_;

	if(style.line_color_.is_some()) {
		const auto& c = *style.line_color_;
		kwargs["color"] = rgba(c);
	}

	return kwargs;
}

static void render_stairs(
	py::object& ax,
	const Hist1DData& h
) {
	auto values = numpy_view(h.values);
	auto edges  = numpy_view(h.edges);

	auto kwargs = make_stairs_kwargs(h.style);

	ax.attr("stairs")(
		values,
		edges,
		**kwargs
	);
}

static void render_errors(
	py::object& ax,
	const Hist1DData& h
) {
	auto centers_data = bin_centers(h);

	auto centers = numpy_view(centers_data);
	auto values  = numpy_view(h.values);
	auto errors  = numpy_view(h.errors);

	auto kwargs = make_line_kwargs(h.style);
	kwargs["marker"] = h.style.marker_.value_or("o");

	ax.attr("errorbar")(
		centers,
		values,
		py::arg("yerr") = errors,
		**kwargs
	);
}

static void render_points(
	py::object& ax,
	const Hist1DData& h
) {
	auto centers_data = bin_centers(h);

	auto centers = numpy_view(centers_data);
	auto values  = numpy_view(h.values);

	auto kwargs = make_line_kwargs(h.style);

	kwargs["linestyle"] = "None";
	kwargs["marker"] = h.style.marker_.value_or("o");

	ax.attr("plot")(
		centers,
		values,
		**kwargs
	);
}

static void render_hist1d(
	py::object& ax,
	const Hist1DData& h
) {
	assert(h.edges.size()  == h.values.size() + 1);
	assert(h.errors.size() == h.values.size());

	switch(h.style.mode_) {
		case HistMode::stairs:
			return render_stairs(ax, h);

		case HistMode::errors:
			return render_errors(ax, h);

		case HistMode::points:
			return render_points(ax, h);
	}
}

void Figure::Default::from(const TObject* obj) {
	if(auto const* g = dynamic_cast<TGraph const*>(obj)) {
		xlabel = g->GetXaxis()->GetTitle();
		ylabel = g->GetYaxis()->GetTitle();
		title  = g->GetTitle();
	}
	else if(auto const* h = dynamic_cast<TH1 const*>(obj)) {
		xlabel = h->GetXaxis()->GetTitle();
		ylabel = h->GetYaxis()->GetTitle();
		title  = h->GetTitle();
	}
	/* Should never reach here, is a private fnc */
}

void Figure::save(const std::filesystem::path& path) const {
	/* First: create the output directories. */
	std::filesystem::create_directories( path.parent_path() );
	ensure_python();

	/* Important if save() is ever called from a thread other than
	 * the one which initialized Python. */
	py::gil_scoped_acquire gil;

	py::dict kwargs;

	if(style_.figsize_.is_some()) {
		auto mpl = py::module_::import("matplotlib");
		const double dpi = style_.save_dpi_.value_or(
			mpl.attr("rcParams")["figure.dpi"].cast<double>()
		);

		const auto [width, height] = *style_.figsize_; // Asserted positive in the setter

		kwargs["figsize"] = py::make_tuple(width / dpi, height / dpi);
		kwargs["dpi"] = dpi;
	}

	auto plt = py::module_::import("matplotlib.pyplot");

	auto result =
		plt.attr("subplots")(**kwargs).cast<py::tuple>();

	py::object fig = result[0];
	py::object ax  = result[1];

	try {
		/* For now we intentionally support only TH1-derived data. */
		for(const auto& drawable : objects_) {
			if(const auto* hist = std::get_if<Hist1DData>(&drawable)) {
				render_hist1d(ax, *hist);
			}
			else {
				throw std::runtime_error(
					"mnd::plot::Figure::save(): "
					"TH2/TGraph rendering is not implemented yet."
				);
			}
		}

		ax.attr("set_xlabel")(
			!style_.xlabel_.empty() ? style_.xlabel_ : default_.xlabel
		);
		ax.attr("set_ylabel")(
			!style_.ylabel_.empty() ? style_.ylabel_ : default_.ylabel
		);
		ax.attr("set_title")(
			!style_.title_.empty() ? style_.title_ : default_.title
		);

		if(style_.xlim_.is_some()) {
			ax.attr("set_xlim")(
				style_.xlim_->first,
				style_.xlim_->second
			);
		}

		if(style_.ylim_.is_some()) {
			ax.attr("set_ylim")(
				style_.ylim_->first,
				style_.ylim_->second
			);
		}

		if(style_.logx_)
			ax.attr("set_xscale")("log");

		if(style_.logy_)
			ax.attr("set_yscale")("log");

		if(style_.grid_) {
			ax.attr("grid")(true);
			ax.attr("set_axisbelow")(true);
			ax.attr("grid")(
				"color"_a = "gray",
				"linestyle"_a = "dashed"
			);
		}

		if(style_.hide_right_and_top_spline_) {
			ax.attr("spines")["right"].attr("set_visible")(false);
			ax.attr("spines")["top"].attr("set_visible")(false);
		}

		if(style_.legend_)
			ax.attr("legend")();

		fig.attr("tight_layout")();

		/* matplotlib infers PDF/PNG/SVG/etc. from the extension. */
		py::dict save_kwargs;

		if(style_.save_dpi_.is_some())
			save_kwargs["dpi"] = *style_.save_dpi_;
		else
			save_kwargs["dpi"] = "figure";

		fig.attr("savefig")(path.string(), **save_kwargs);

		plt.attr("close")(fig);
	}
	catch(...) {
		/* Don't leak matplotlib figures if a Python call throws. */
		plt.attr("close")(fig);
		
		throw;
	}

	fmt::println(stdout, "[PYTHON]: Figure::save(): output file '{}' saved as: '{}'",
		path.filename().string(), path.string());
}

