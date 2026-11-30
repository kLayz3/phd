#include "../../includes/monad/accessories/formatting.hxx"

#include "ExitLineResiduals.hh"

#include <fstream>
#include <TH2D.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1.h>
#include <TTree.h>
#include <TVirtualPad.h>
#include <array>
#include <memory>
#include <optional>
#include <string>
#include <vector>

constexpr u32 N_PAIRS = 4;
constexpr u32 N_DET   = 2*N_PAIRS;

constexpr auto nil = std::nullopt;

// root -l 'sim/transport/draw_transport.C("transport_9C.root")'
void draw_transport(const char* filename = "foot_transport.root", const char* pdf = "") {
	std::unique_ptr<TFile> file{TFile::Open(filename, "READ")};
	if(!file || file->IsZombie()) {
		ERROR("Cannot open {}", filename);
	}
	auto* tree = file->Get<TTree>("crossings");
	if(!tree || tree->GetEntries() == 0) {
		ERROR("Missing or empty crossings tree in {}", filename);
	}
	static u32 counter = 0;
	auto draw = [&](const std::string& expression, const std::string& cut,
		const std::string& title,
		std::optional<u32> nbinsx = nil,
		std::optional<std::array<double,2>> xrange = nil,
		bool two_dimensional = false,
		std::optional<u32> nbinsy = nil,
		std::optional<std::array<double,2>> yrange = nil)
	{
		const std::string name = "transport_plot_" + std::to_string(counter++);
		std::string draw_expr = expression + ">>" + name;
		draw_expr += "(";
		if(nbinsx.has_value()) {
			draw_expr += fmt::to_string(*nbinsx);
		}
		if(xrange.has_value()) {
			if(!nbinsx.has_value())
				ERROR("Must give also nbinsx, hello?");
			draw_expr += fmt::format(",{:.6f},{:.6f}", (*xrange)[0], (*xrange)[1]);
		}
		if(two_dimensional) {
			if(nbinsy.has_value()) {
				if(!nbinsx.has_value() or !xrange.has_value()) /* In this case, x ranges must also be given! */
					ERROR("Wanting to pass in nbinsy, but nbinsx/xrange not fully quantified.");
				draw_expr += fmt::format(",{}", *nbinsy);
			}
			if(yrange.has_value()) {
				if(!nbinsy.has_value())
					ERROR("Must give also nbinsy, hello?");
				draw_expr += fmt::format(",{:.6f},{:.6f}", (*xrange)[0], (*xrange)[1]);
			}
		}
		draw_expr += ")";
		if(tree->Draw(draw_expr.c_str(), cut.c_str(), "goff") < 0) {
			ERROR("Cannot plot {}", expression);
		}
		std::unique_ptr<TH1> h{tree->GetHistogram()};
		if(!h) ERROR("Cannot retrieve histogram for {}", expression);
		h->SetDirectory(nullptr);
		h->SetTitle(title.c_str());
		h->SetFillColor(kRed+2);
		h->SetFillStyle(1001);
		// Pads retain their own histograms after this helper and the input file are destroyed.
		h->DrawCopy(two_dimensional ? "COLZ" : "HIST");
		gPad->SetGrid();
	};

	auto* measurements = new TCanvas("TransportMeasurements", "Unsmeared scalar measurements", 1800, 900);
	measurements->Divide(4, 2);

	auto* positions = new TCanvas("TransportPositions", "True midplane positions", 1800, 900);
	positions->Divide(4, 2);

	auto* angles = new TCanvas("TransportDeflections", "Accumulated deflections from entrance direction", 1800, 1400);
	angles->Divide(4, 4);

	constexpr u32 nbins = 300;
	std::string number_present;
	for(u32 i=0; i<8; ++i) {
		const std::string measurement = fmt::format("d{}_measurement_mm", i);
		const std::string xlabel = fmt::format("d{}_x_mm", i);
		const std::string ylabel = fmt::format("d{}_y_mm", i);
		const std::string label = fmt::format("FOOT detector {}", i);
		const std::string cut = fmt::format("d{}_present", i);
		if(i) number_present += "+";
		number_present += cut;
		measurements->cd(i+1);
		draw(measurement, cut, label+";Bare readout-axis position [mm];Count");

		positions->cd(i+1);
		draw(fmt::format("{}:{}", ylabel, xlabel), cut, fmt::format("{};True x [mm];True y [mm]", label),
			nbins, {{-3,3}}, /*2D*/true,
			nbins, {{-3,3}}
		);

		angles->cd(i+1);
		draw(fmt::format("1000*(d{}_ax-beam_ax)", i), cut,
			fmt::format("{};a_{{x}} - a_{{x,entrance}} [mrad];Count", label), nbins, {{-4, 4}}
		);
		
		angles->cd(i+9);
		draw(fmt::format("1000*(d{}_ay-beam_ay)", i), cut,
			fmt::format("{};a_{{y}} - a_{{y,entrance}} [mrad];Count", label), nbins, {{-4, 4}}
		);
	}

	auto* overview = new TCanvas("TransportOverview", "Telescope transport overview", 1400, 1000);
	overview->Divide(2, 2);
	overview->cd(1); draw(number_present, "", "Crossed measurement planes;Number of planes;Events");
	overview->cd(2); draw("1000*(d7_ax-beam_ax)", "d7_present",
		"Last-plane deflection;a_{x} - a_{x,entrance} [mrad];Count", nbins, {{-3,3}});
	overview->cd(3); draw("1000*(d7_ay-beam_ay):1000*(d7_ax-beam_ax)", "d7_present",
		"Last-plane deflection;#Delta a_{x} [mrad];#Delta a_{y} [mrad]",
			nbins, {{-3,3}}, /*2D*/true,
			nbins, {{-3,3}}
	);
	overview->cd(4); draw("d0_kinetic_MeV-d7_kinetic_MeV", "d0_present && d7_present",
		"Energy lost between first and last midplanes;Energy loss [MeV];Count");

	std::vector<TCanvas*> canvases{overview, measurements, positions, angles};
	std::ifstream info(std::string(filename) + ".json");
	if(info) {
		nlohmann::json metadata;
		info >> metadata;
		tree->SetBranchStatus("*", 0);
		transport::ExitLineResiduals exit_line(*tree, metadata);
		for(Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
			if(tree->GetEntry(entry) <= 0) ERROR("Cannot read transport entry {}", entry);
			exit_line.fill();
		}
		tree->ResetBranchAddresses();
		auto* residuals = new TCanvas("TransportExitResiduals", "Target-exit line residuals", 1800, 900);
		residuals->Divide(4, 2);
		for(size_t i = 0; i < exit_line.hist.size(); ++i) {
			residuals->cd(i + 1);
			exit_line.hist[i]->DrawCopy("HIST");
			gPad->SetGrid();
		}
		canvases.push_back(residuals);
		if(exit_line.complete >= 2) {
			auto* covariance = new TCanvas("TransportExitCovariance", "Scattering covariance", 900, 800);
			covariance->cd();
			const auto title = fmt::format("Exit-line covariance [mm^{{2}}], {} complete events;Detector;Detector",
				exit_line.complete);
			TH2D matrix("exit_covariance", title.c_str(), N_DET, 0, N_DET, N_DET, 0, N_DET);
			matrix.SetDirectory(nullptr);
			matrix.SetStats(false);
			const auto cov = exit_line.covariance();
			for(u32 i = 0; i < N_DET; ++i) {
				const auto label = fmt::format("FOOT{}", i);
				matrix.GetXaxis()->SetBinLabel(i + 1, label.c_str());
				matrix.GetYaxis()->SetBinLabel(N_DET - i, label.c_str());
				for(u32 j = 0; j < N_DET; ++j)
					matrix.SetBinContent(j + 1, N_DET - i, cov(i, j));
			}
			matrix.DrawCopy("COLZ TEXT X+");
			canvases.push_back(covariance);
		} else {
			WARN("Only {} complete events; covariance requires at least two", exit_line.complete);
		}
	} else {
		WARN("Missing {}.json; exit-line plots require the transport geometry", filename);
	}
	for(auto* c: canvases) {
		c->Modified();
		c->Update();
	}

	if(pdf && *pdf) {
		WARN("Dumping the canvases into a pdf: '{}'", pdf);
		overview->Print((std::string(pdf)+"[").c_str());
		for(auto* c: canvases) c->Print(pdf);
		overview->Print((std::string(pdf)+"]").c_str());
	}

	WARN("{} generated particles. Positions include transport but no detector smearing.\n", tree->GetEntries());
}
