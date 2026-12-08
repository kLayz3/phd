#include <TCanvas.h>
#include <TClass.h>
#include <TDirectory.h>
#include <TError.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

/* This macro simply extracts the same 1D/2D histogram from two files,
 * asserts that their binning X for TH1* and X&&Y for TH2* is identical,
 * then loops over each bin and does a comparison, according to the `Mode` policy */
enum Mode : unsigned { Ratio = 1u, Difference = 2u, Both = Ratio | Difference };
enum class Log { No, Yes };
enum class DoList { No, Yes };
enum class Smooth { No, Yes };

using pf = std::unique_ptr<TFile>;
void list_objects(pf );

static void draw_both(TH1& difference, const TH1& ratio, Log log) {
	const bool log_ratio = log == Log::Yes;
	const auto ratio_coordinate = [log_ratio](double value) {
		if(value < 0. || (log_ratio && value == 0.))
			return std::numeric_limits<double>::quiet_NaN();
		return log_ratio ? std::log10(value) : value;
	};

	double ratio_min = log_ratio ? std::numeric_limits<double>::infinity() : 0.;
	double ratio_max = log_ratio ? -std::numeric_limits<double>::infinity() : 0.;
	for(int ix = 1; ix <= ratio.GetNbinsX(); ++ix) {
		const double value = ratio_coordinate(ratio.GetBinContent(ix));
		if(!std::isfinite(value)) continue;
		ratio_min = std::min(ratio_min, value);
		ratio_max = std::max(ratio_max, value);
	}
	if(log_ratio) {
		if(std::isfinite(ratio_min)) {
			const double padding = ratio_max > ratio_min ? 0.1 * (ratio_max - ratio_min) : 0.1;
			ratio_min -= padding;
			ratio_max += padding;
		} else {
			ratio_min = -1.;
			ratio_max = 1.;
		}
	} else {
		ratio_max = ratio_max > 0. ? 1.1 * ratio_max : 1.;
	}

	const double difference_min = difference.GetMinimum();
	const double difference_max = difference.GetMaximum();
	const double span = difference_max - difference_min;
	const double padding = 0.1 * (span > 0. ? span : std::max(1., std::abs(difference_min)));
	double left_min = difference_min - padding;
	double left_max = difference_max + padding;
	if(difference_min >= 0.) left_min = std::max(0., left_min);
	else if(difference_max <= 0.) left_max = std::min(0., left_max);

	const auto to_left_axis = [&](double value) {
		return left_min + (value - ratio_min) / (ratio_max - ratio_min) * (left_max - left_min);
	};

	auto* canvas = new TCanvas("comparison_canvas", "comparison_canvas", 1600, 900);
	canvas->SetRightMargin(0.14);
	difference.SetMinimum(left_min);
	difference.SetMaximum(left_max);
	difference.SetLineColor(kBlue);
	difference.SetLineWidth(2);
	difference.GetYaxis()->SetAxisColor(kBlue);
	difference.GetYaxis()->SetLabelColor(kBlue);
	difference.GetYaxis()->SetTitleColor(kBlue);
	difference.DrawCopy("HIST");
	gStyle->SetGridColor(kBlack);
	canvas->SetGrid();
	canvas->Update();

	const double xmin = difference.GetXaxis()->GetXmin();
	const double xmax = difference.GetXaxis()->GetXmax();
	TLine reference;
	reference.SetLineStyle(2);
	if(left_min < 0. && 0. < left_max) {
		reference.SetLineColor(kBlue);
		reference.DrawLine(xmin, 0., xmax, 0.);
	}
	const double ratio_one = ratio_coordinate(1.);
	if(ratio_min < ratio_one && ratio_one < ratio_max) {
		reference.SetLineColor(kRed);
		const double y = to_left_axis(ratio_one);
		reference.DrawLine(xmin, y, xmax, y);
	}

	// Draw a step curve in the left-axis coordinates, breaking at undefined ratio bins.
	TGraph step;
	step.SetLineColor(kRed);
	step.SetLineWidth(2);
	for(int ix = 1; ix <= ratio.GetNbinsX(); ++ix) {
		const double value = ratio_coordinate(ratio.GetBinContent(ix));
		if(std::isfinite(value)) {
			const double y = to_left_axis(value);
			step.AddPoint(ratio.GetXaxis()->GetBinLowEdge(ix), y);
			step.AddPoint(ratio.GetXaxis()->GetBinUpEdge(ix), y);
		} else if(step.GetN() != 0) {
			step.DrawClone("L SAME");
			step.Set(0);
		}
	}
	if(step.GetN() != 0) step.DrawClone("L SAME");

	const double right_min = log_ratio ? std::pow(10., ratio_min) : ratio_min;
	const double right_max = log_ratio ? std::pow(10., ratio_max) : ratio_max;
	auto* axis = new TGaxis(xmax, left_min, xmax, left_max, right_min, right_max, 510,
		log_ratio ? "+LG" : "+L");
	axis->SetBit(TObject::kCanDelete);
	axis->SetTitle(ratio.GetYaxis()->GetTitle());
	axis->SetLineColor(kRed);
	axis->SetLabelColor(kRed);
	axis->SetTitleColor(kRed);
	axis->Draw();
	canvas->Modified();
	canvas->Update();
}

auto compare_histos(
	std::string file_0 = "",
	std::string file_1 = "",
	std::string hist_name = "",
	unsigned mode = Mode::Ratio,
	Log log = Log::No,
	DoList list = DoList::No,
	Smooth smooth = Smooth::No
) -> void {
	std::pair<pf,pf> f;
	f.first.reset(TFile::Open(file_0.c_str(), "READ"));
	if(!f.first || f.first->IsZombie()) {
		Error("compare_histos", "Cannot open first file '%s'.", file_0.c_str());
		return;
	}
	if(list == DoList::Yes) {
		list_objects(std::move(f.first));
		return;
	}

	f.second.reset(TFile::Open(file_1.c_str(), "READ"));
	if(!f.second || f.second->IsZombie()) {
		Error("compare_histos", "Cannot open second file '%s'.", file_1.c_str());
		return;
	}

	/* Search the histogram in all the underlying objects.
	 * Either it is saved directly or saved in a Canvas, in optional Pad. */

	/* Recursive lambda. Lol. Simply passes itself as first arg, descending down the objects. */
	auto find_hist = [&](auto&& self, auto& parent) -> TH1* {
		using Parent = std::decay_t<decltype(parent)>;

		if constexpr(std::is_base_of_v<TDirectory, Parent>) {
			if(auto* h = parent.template Get<TH1>(hist_name.c_str()))
				return h;

			for(auto* obj : *parent.GetListOfKeys()) {
				auto* key = static_cast<TKey*>(obj);
				auto* type = TClass::GetClass(key->GetClassName());
				if(!type) continue;

				if(type->InheritsFrom(TDirectory::Class())) {
					if(auto* dir = parent.template Get<TDirectory>(key->GetName()))
						if(auto* h = self(self, *dir)) return h;
				} else if(type->InheritsFrom(TPad::Class())) {
					if(auto* pad = parent.template Get<TPad>(key->GetName()))
						if(auto* h = self(self, *pad)) return h;
				}
			}
		} else {
			auto* objects = parent.GetListOfPrimitives();
			if(!objects) return nullptr;

			for(auto* obj : *objects) {
				if(auto* h = dynamic_cast<TH1*>(obj); h && (hist_name == h->GetName()))
					return h;
				if(auto* pad = dynamic_cast<TPad*>(obj))
					if (auto* h = self(self, *pad)) return h;
			}
		}

		return nullptr;
	};

	auto* h0 = find_hist(find_hist, *f.first);
	auto* h1 = find_hist(find_hist, *f.second);

	if(!h0 || !h1) {
		Error("compare_histos", "Histogram '%s' was not found in '%s'.",
			hist_name.c_str(), h0 ? file_1.c_str() : file_0.c_str());
		return;
	}

	const int dimension = h0->GetDimension();
	if(dimension != h1->GetDimension() || (dimension != 1 && dimension != 2)) {
		Error("compare_histos", "Expected two 1D or two 2D histograms, got dimensions %d and %d.",
			dimension, h1->GetDimension());
		return;
	}

	const bool ratio = mode & Mode::Ratio;
	const bool difference = mode & Mode::Difference;
	const bool both = ratio && difference;
	if(mode == 0 || (mode & ~Mode::Both) != 0) {
		Error("compare_histos", "Unknown comparison mode %u.", mode);
		return;
	}
	if(both && dimension != 1) {
		Error("compare_histos", "Combined mode requires two 1D histograms.");
		return;
	}

	auto bin_edges = [](const TAxis& axis) {
		std::vector<double> edges;
		edges.reserve(axis.GetNbins() + 1);
		for(int i = 1; i <= axis.GetNbins() + 1; ++i)
			edges.push_back(axis.GetBinLowEdge(i));
		return edges;
	};
	const bool is_2d = dimension == 2;
	const auto x = bin_edges(*h0->GetXaxis());
	const auto y = is_2d ? bin_edges(*h0->GetYaxis()) : std::vector<double>{};
	if(x != bin_edges(*h1->GetXaxis()) || (is_2d && y != bin_edges(*h1->GetYaxis()))) {
		Error("compare_histos", "The histograms have different bin edges.");
		return;
	}

	const bool smoothed = smooth == Smooth::Yes;

	const int nx = h0->GetNbinsX();
	const int ny = is_2d ? h0->GetNbinsY() : 1;
	auto make_hist = [&](const char* name, const char* operation) -> std::unique_ptr<TH1> {
		// Store fractional ratios and signed differences even when the inputs use integer bins.
		std::unique_ptr<TH1> hist;
		if(is_2d)
			hist = std::make_unique<TH2D>(name, "", nx, x.data(), ny, y.data());
		else
			hist = std::make_unique<TH1D>(name, "", nx, x.data());
		hist->SetDirectory(nullptr);
		hist->SetStats(false);
		hist->GetXaxis()->SetTitle(h0->GetXaxis()->GetTitle());
		if(is_2d) {
			hist->GetYaxis()->SetTitle(h0->GetYaxis()->GetTitle());
			hist->GetZaxis()->SetTitle(operation);
		} else {
			hist->GetYaxis()->SetTitle(operation);
		}
		return hist;
	};
	auto ratio_hist = ratio ? make_hist("comparison_ratio", "First / second") : nullptr;
	auto difference_hist = difference ? make_hist("comparison_difference", "First - second") : nullptr;

	const int radius_x = smoothed ? 2 : 0;
	const int radius_y = smoothed && is_2d ? 2 : 0;
	for(int iy = 1; iy <= ny; ++iy) {
		for(int ix = 1; ix <= nx; ++ix) {
			double lhs = 0., rhs = 0.;
			int weight_sum = 0;
			// Clip the triangular window to regular bins before calling GetBin.
			for(int dy = std::max(-radius_y, 1 - iy); dy <= std::min(radius_y, ny - iy); ++dy) {
				const int wy = radius_y + 1 - std::abs(dy);
				for(int dx = std::max(-radius_x, 1 - ix); dx <= std::min(radius_x, nx - ix); ++dx) {
					const int weight = wy * (radius_x + 1 - std::abs(dx));
					const int bin = h0->GetBin(ix + dx, iy + dy);
					lhs += weight * h0->GetBinContent(bin);
					rhs += weight * h1->GetBinContent(bin);
					weight_sum += weight;
				}
			}
			if(difference_hist) {
				// The common weight sum cancels in a ratio but normalizes a difference.
				difference_hist->SetBinContent(difference_hist->GetBin(ix, iy), (lhs - rhs) / weight_sum);
			}
			if(ratio_hist) {
				const int bin = ratio_hist->GetBin(ix, iy);
				if(rhs != 0.)
					ratio_hist->SetBinContent(bin, lhs / rhs);
				else if(both)
					ratio_hist->SetBinContent(bin, std::numeric_limits<double>::quiet_NaN());
			}
		}
	}

	if(both) {
		draw_both(*difference_hist, *ratio_hist, log);
		return;
	}

	auto& result = ratio ? *ratio_hist : *difference_hist;
	auto* canvas = new TCanvas(ratio ? "ratio_canvas" : "difference_canvas", result.GetTitle(), 1200, 800);
	if(log == Log::Yes) {
		if(result.GetMaximum() > 0.) {
			result.SetMinimum(0.5 * result.GetMinimum(0.));
			if(is_2d) canvas->SetLogz();
			else canvas->SetLogy();
		} else {
			Warning("compare_histos", "A log scale needs positive bins. Drawing on a linear scale.");
		}
	}
	result.DrawCopy(is_2d ? "COLZ" : "HIST");
	canvas->Update();
}

/* List saved objects and descend into directories, pads, and histogram function lists. */
void list_objects(pf file) {
	if(!file || file->IsZombie()) {
		Error("list_objects", "No readable ROOT file supplied.");
		return;
	}

	auto print = [](const char* type, const char* name, size_t depth) {
		std::cout << std::string(2 * depth, ' ') << type << ' ' << name << '\n';
	};
	auto list_children = [&](auto&& self, TObject& parent, size_t depth) -> void {
		if(auto* dir = dynamic_cast<TDirectory*>(&parent)) {
			for(auto* obj : *dir->GetListOfKeys()) {
				auto* key = static_cast<TKey*>(obj);
				print(key->GetClassName(), key->GetName(), depth);

				// Read containers only. Leaf names and types are already in the key.
				auto* type = TClass::GetClass(key->GetClassName());
				if(type && (type->InheritsFrom(TDirectory::Class()) ||
					type->InheritsFrom(TPad::Class()) || type->InheritsFrom(TH1::Class()))) {
					std::unique_ptr<TObject> child{key->ReadObj()};
					if(child) self(self, *child, depth + 1);
				}
			}
			return;
		}

		TList* children = nullptr;
		if(auto* pad = dynamic_cast<TPad*>(&parent))
			children = pad->GetListOfPrimitives();
		else if(auto* hist = dynamic_cast<TH1*>(&parent))
			children = hist->GetListOfFunctions();
		if(!children) return;

		for(auto* obj : *children) {
			print(obj->ClassName(), obj->GetName(), depth);
			self(self, *obj, depth + 1);
		}
	};

	list_children(list_children, *file, 0);
}
