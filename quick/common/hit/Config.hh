#pragma once

#include "Alias.hh"

using rho_pad_config_t = std::tuple<
	u32,    // Font-type
	double, // Font-size [inches]
	bool    // Hide statistics box
>;
using decay_text_config_t = std::tuple<
	double, // Font-size [inches]
	bool,   // True = do fill, No = false
	u32     // Fill color in hex
>;

struct SingleSelect {
	Nucleus fragment;
	u32 index;
	Interval qcut {}; // doesn't get parsed into. Is set later.
};
std::istream& operator>>(std::istream&, SingleSelect& );
std::ostream& operator<<(std::ostream&, const SingleSelect& );

using Select = std::vector<SingleSelect>;
std::vector<Nucleus> flatten_selected(const Select& );

struct Config {
	std::vector<std::string> fileName, info;
	double distance_cut = NAN;

	bool sci_select_q = false;
	Option<A2> sci21_cut;
	Option<A2> sci22_cut;
	Option<A2> sci31_cut;
	size_t max_events = -1;
	u32 nthreads = 1;

	Select selected{};
	std::map<AtomicNumber, A2> charge_cvt;
	bool do_scaling = false;
	bool fmt_isotope = false;
	std::vector<canvas::Extension> save = {};

	A3 theta_binning = {200,0,200};
	A3 rho_binning = {300,0,300};
	A3 q_binning = {80, 0, 7.5};
	A3 all_q_binning = {700, 0, 7.5};
	A3 score_binning = {200, 0, 30};
	
	rho_pad_config_t rho_config{ 132, 0.045, false };
	/* Few params really only related to the pyplot histogram. */
	std::string rho_title, rho_xlabel;
	Option<double> py_linewidth;
	Option<RGBA> py_fillcol = mnd::Some{ DEFAULT_FILL_COL_EX };
	Option<RGBA> py_linecol;

	mnd::style::Map ua_style;
	std::vector<mnd::style::Map> rv_style;
	
	bool hide_platex_coeffs = false;
	bool hide_rho_title = false;
	bool keep_simple = false;
	bool hide_plots = false;

	bool test = false;

	Config(CLI::App& app) {
		add_logged_option(app, "-f,--file", fileName, "Pass one or more file names, delimited by ','")
			->delimiter(',')
			->check(CLI::ReadPermissions);
		add_logged_option<DisplayDefault::No>(app, "-m,--max-events", max_events,
			"Max events (at most) taken from each ROOT file. Default: all entries.");
		add_logged_option(app, "-s,--select", selected, "Select which fragments to explicity gate upon, delimited by ':'")
			->delimiter(':')
			->type_name("ELEM,N | A,B,N");
		add_logged_option(app, "-q,--charge", charge_cvt,
			"User-defined gates for ranged of charges which are descretized by the FOOT. "
			"Default taken from a comptime lookup-table. "
			"E.g.: -q He:1.4,2.6 ."
			"rg -F 'elem_to_a2(A' -A10");
		add_logged_option<DisplayDefault::No>(app, "-d,--distance", distance_cut,
			"Distance from vertex cut (all tracks must be below this threshold). Default no cut. "
			"NOTE: not assigning this field will default to simple angles between all FOOT tracks.")
			->check(CLI::Range(0.0, 10.0));
		add_logged_flag(app, "--sci-q,!--sci-qdc", sci_select_q,
			"Toggle between SCI Q (fully calibrated) or cal level's QDC measurements for scintillators particle Z estimate.");
		add_logged_option(app, "--sci21", sci21_cut, "SCI21 Q/QDC cut (also implying multiplicity-relatedty 1).")
			->delimiter(',');
		add_logged_option(app, "--sci22", sci22_cut, "SCI22 Q/QDC cut (also implying multiplicity 1).")
			->delimiter(',');
		add_logged_option(app, "--sci31", sci31_cut, "SCI31 Q/QDC cut (also implying multiplicity 1).")
			->delimiter(',');
		add_logged_flag(app, "--scaling", do_scaling, "Rescale the ρ angle based on the "
			"calculated kinetic energy of the reaction inside the target");
		add_logged_option(app, "-o,--save", save, "Save the resulting canvases as one or more extensions.")
			->delimiter(',');
		add_logged_option(app, "-i,--info", info,
			"Sequence of strings, such that the output will be saved descending these directories in autosave.")
			->delimiter(',');
		add_logged_option(app, "-n,--nthreads", nthreads,
			"Run the process multithreaded. One file per thread."
			)->check(CLI::PositiveNumber);
		add_logged_option(app, "--rho-binning", rho_binning, "Binning of the ρ-value, in mrad.")
			->delimiter(',');
		add_logged_option(app, "--q-binning", q_binning, "Binning of the FOOT tracks' charge values.")
			->delimiter(',');
		add_logged_option(app, "--total-q-binning", all_q_binning,
			"Binning of the wholesome FOOT tracks' charge values. "
			"Done before any FOOT selection; events just need to pass SCI selection.")
			->delimiter(',');
		add_logged_option(app, "--theta-binning", theta_binning,
			"Binning of the θ values, in mrad. This represents the angle between heavy fragment and all the lighter ones.")
			->delimiter(',');
		add_logged_option(app, "--score-binning", score_binning,
			"Binning of the track score values, a.u.. Used only for debug histograms.")
			->delimiter(',');
		add_logged_option(app, "--rho-title", rho_title, "Title of the ρ-value histogram. Can be latex'ed (inside \'\' block)");
		add_logged_option(app, "--rho-xlabel", rho_xlabel, "X-axis label of the ρ-value histogram. Can be latex'ed (inside \'\' block)");
		add_logged_option(app, "--rho-tstyle", rho_config, "Configure the ROOT style of ρ-value 1D histogram.\n"
			"Arg[0]: font style.\nArg[1]: font width (in inches).\nArg[2]: true => show statistics box.")
			->delimiter(',');
		add_logged_option(app, "--py-linewidth", py_linewidth, "Linewidth for the ρ-value histogram to be exported from Python.");
		add_logged_option(app, "--py-fillcol", py_fillcol, "Line col (ARGB) for the ρ-value histogram to be exported from Python. "
			"By default, taken from original TH1P")
			->default_str( fmt::format("{}", fmt::streamed(DEFAULT_FILL_COL_EX)) );
		add_logged_option(app, "--py-linecol", py_linecol, "Line col (ARGB) for the ρ-value histogram to be exported from Python. "
			"If left as none, taken from original TH1P");
		add_logged_flag(app, "--fmt-isotope", fmt_isotope,
			"Add Isotope indicator inside the autogenerated LaTeX labels for ρ-value");
		add_logged_flag(app, "--hide-platex-coeffs,!--show-platex-coeffs", hide_platex_coeffs,
			"Hide the PLatex generated text in the bottom-right canvas of multiplicity-related canvas.");
		add_logged_flag(app, "--hide-rho-title,!--show-rho-title", hide_rho_title,
			"Hide ρ-histogram title and the equation.");
		add_logged_flag(app, "--keep-simple,!--no-simple", keep_simple,
			"Keep the ρ-axis label simple as \"ρ [mrad]\" instead of having it also say beta-corrected. "
			"Remove the histogram title, as in Physical Review C author guidelines (https://journals.aps.org/prc/info/infoC.html)");
		add_logged_flag(app, "--hide-plots,!--show-plots", hide_plots,
			"Save plots without opening ROOT windows.");
		add_logged_option(app, "--upper-axis-style", ua_style, fmt::format(
			"Style the upper axis on ρ-related plots. {}", mnd::style::UpperAxis::descr)
		);
		add_logged_option_seq(app, "--rho-line", rv_style, fmt::format(
			"Add one line to the ρ histogram per occurrence. Use 'key=value;key=value' and supply energy in MeV. {}",
			mnd::style::Line::descr), {'=', ';'}
		);
		add_logged_flag(app, "--test", test, "Test the CLI. Once parsed, just exit the program.");
	}
};

/* Target format: "4He,2" */
inline std::istream& operator>>(std::istream& is, SingleSelect& out) {
	std::string s;
	is >> s;
	auto parts = mnd::split_view(s, ','); // vector<string_view>

	switch(parts.size()) { // {elem, n}, e.g.: { "4He"sv, "2"sv }
		case(2) : {
			Nucleus nuc;
			try {
				nuc = Nucleus::get_ion(std::string{parts[0]}, true, "std::istream& operator>>");
			} catch(std::exception& e) {
				YELL("{}\n", e.what());
				is.setstate(std::ios::failbit);
				return is;
			}

			Option<u32> n = mnd::stou(parts[1]);
			if(n.is_none()) {
				is.setstate(std::ios::failbit);
				return is;
			}

			out = SingleSelect {
				.fragment = std::move(nuc),
				.index = n.unwrap()
			};
			break;
		}
		default:
			is.setstate(std::ios::failbit);
	}
	return is;
}

inline std::ostream& operator<<(std::ostream& os, const SingleSelect& x) {
	return os << x.fragment << ':' << x.index;
}

inline std::vector<Nucleus> flatten_selected(const Select& selected) {
	std::vector<Nucleus> out;
	for(const auto& [nuc, nitems, _] : selected) {
		for(u32 i=1; i <= nitems; ++i) {
			out.push_back(nuc);
		}
	}
	return out;
}
