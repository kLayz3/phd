#pragma once
#include "Decay.hh"
#include "TransportConfig.hh"
#include "util/PrettyHisto.h"
#include "util/MacroHelpers.h"
#include <map>
#include <optional>
#include <tuple>
#include "Eigen/Core"

#include <string>

struct HistConfig {
	inline static constexpr auto fill = mnd::col::literals::operator""_c(0x91E965)
		+ mnd::col::literals::operator""_o(0.77L);
	A3 theta_binning{200, 0, 200}, rho_binning{300, 0, 300};
	A3 q_binning{80, 0, 7.5}, all_q_binning{700, 0, 7.5};
	std::tuple<u32, double, bool> rho_style{132, 0.045, false};
	double distance_cut = NAN;
	bool do_scaling = false;
	bool close_hit_merging = false;
	bool log_y = false;
	double merge_distance = 3.0;
	std::vector<canvas::Extension> save;
	std::vector<std::string> info;

	void add_options(CLI::App& app);
};

struct Histos {
	TH1P h1_track_mult;
	TH1P h1_foots_fired;
	TH2P h2_q_vs_mult;
	TH2P h2_score_vs_mult;
	TH1P h1_foot_q;
	TH1P h1_track_q;
	TH2P h2_track_distance;
	TH1P h1_track_distance;
	TH1P h1_angle_ex;
	TH2P h2_vertex_z;
	TH2P h2_vertex_x;
	TH2P h2_nlayers_hit;
	TH2P h2_rho_vs_theta;
	struct ThetaHistograms {
		TH2P theta1_vs_theta2, rho_vs_opening;
		explicit ThetaHistograms(const HistConfig& cfg);
	};
	std::optional<ThetaHistograms> theta;

	struct RhoHistograms {
		TH1P generated, transported, resolved, unmerged_reco;
		explicit RhoHistograms(const HistConfig&);
	} rho;

	Histos(const HistConfig& cfg, size_t track_count);
};

struct BeamReference {
	phy::Nucleus ion;
	double entrance_energy, mean_x, target_thickness;
};

struct Analysis {
	std::array<
		Eigen::Matrix<double, 4, transport::N>,
		1 << (transport::N / 2)
	> fits; // QR decomp, just like in includes/util/FTrack.h

	std::map<u32, Measurements> intrinsic;
	Histos h;
	const HistConfig& config;
	BeamReference beam;
	double beta_gamma, merge_distance;

	Analysis(
		const transport::Config& ,
		const HistConfig& ,
		const std::vector<Resonance>& ,
		const nlohmann::json& , // covariance
		BeamReference
	);

	void record(const ReactionEvent&);
	void write();
};
