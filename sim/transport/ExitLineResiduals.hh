#pragma once

#include "../../includes/monad/accessories/formatting.hxx"
#include "../../includes/monad/accessories/meta.hxx"
#include "../../includes/nlohmann/json.hpp"

#include <TH1D.h>
#include <TMatrixDSym.h>
#include <TTree.h>
#include <array>
#include <memory>

// Positions and slopes at the generator entrance define the target-exit line
// because the transport model has no intervening material.
namespace transport {
struct ExitLineResiduals {
	std::array<int, 8> present{};
	std::array<double, 8> measurement{};
	std::array<std::unique_ptr<TH1D>, 8> hist;
	Long64_t complete = 0;

	ExitLineResiduals(TTree& tree, const nlohmann::json& metadata) {
		auto bind = [&](const std::string& name, auto& value) {
			tree.SetBranchStatus(name.c_str(), 1);
			if(tree.SetBranchAddress(name.c_str(), &value) < 0)
				ERROR("Invalid crossing branch {}", name);
		};
		bind("beam_x_mm", x);
		bind("beam_y_mm", y);
		bind("beam_ax", ax);
		bind("beam_ay", ay);
		const double entrance = metadata.at("beam_entrance_z_mm");
		for(const auto& plane: metadata.at("planes")) {
			const size_t i = plane.at("index");
			if(i >= hist.size() || hist[i]) ERROR("Invalid detector index {}", i);
			a[i] = plane.at("a");
			b[i] = plane.at("b");
			dz[i] = plane.at("z_mm").get<double>() - entrance;
			offset[i] = plane.at("offset_mm");
			bind(fmt::format("d{}_present", i), present[i]);
			bind(fmt::format("d{}_measurement_mm", i), measurement[i]);
			const auto name = fmt::format("exit_line_residual_d{}_mm", i);
			const auto title = fmt::format("d{} ({});Crossing - exit-line prediction [mm];Count",
				i, plane.at("axis").get<std::string>());
			hist[i] = std::make_unique<TH1D>(name.c_str(), title.c_str(), 300, 0., 0.);
			hist[i]->SetDirectory(nullptr);
			hist[i]->SetStatOverflows(TH1::kConsider);
		}
		for(const auto& h: hist) if(!h) ERROR("Missing plane in transport metadata");
	}

	void fill() {
		std::array<double, 8> residual;
		bool all = true;
		for(size_t i = 0; i < hist.size(); ++i) {
			const double prediction = a[i]*(x + dz[i]*ax) + b[i]*(y + dz[i]*ay) - offset[i];
			residual[i] = measurement[i] - prediction;
			if(present[i] && mnd::isfinite(residual[i]))
				hist[i]->Fill(residual[i]);
			else
				all = false;
		}
		if(!all) return;

		// Multivariate Welford update on complete events, including histogram overflows.
		++complete;
		std::array<double, 8> delta;
		for(size_t i = 0; i < delta.size(); ++i) {
			delta[i] = residual[i] - mean[i];
			mean[i] += delta[i]/complete;
		}
		for(size_t i = 0; i < delta.size(); ++i)
			for(size_t j = 0; j <= i; ++j)
				sum(i, j) += delta[i]*(residual[j] - mean[j]);
	}

	TMatrixDSym covariance() const {
		if(complete < 2) ERROR("Sample covariance needs two complete crossings");
		TMatrixDSym result(8);
		for(int i = 0; i < 8; ++i)
			for(int j = 0; j <= i; ++j)
				result(i, j) = result(j, i) = sum(i, j)/(complete - 1);
		return result;
	}

private:
	double x{}, y{}, ax{}, ay{};
	std::array<double, 8> a{}, b{}, dz{}, offset{}, mean{};
	TMatrixDSym sum{8};
};
} // namespace transport
