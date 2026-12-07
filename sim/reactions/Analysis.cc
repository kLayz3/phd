#include "Analysis.hh"
#include "ExperimentAssumptions.hh"
#include "Randomize.hh"
#include "TLegend.h"
#include "util/Interval.hxx"
#include <bitset>
#include "Eigen/QR"
#include "TCanvas.h"
#include "TF1.h"
#include "TPaveText.h"
#include "util/TextUtils.h"

using mnd::geom::Line3D;
using namespace mnd::col::literals;
using namespace std::literals;

namespace {
constexpr auto n_pairs = transport::N / 2;

size_t tracking_index(const transport::Plane& plane) {
	return 2 * plane.pair + (plane.u ? 0 : 1);
}

double length_scale(const nlohmann::json& unit_json) {
	const auto unit = unit_json.get<std::string>();
	if(unit == "nm") return 1e-6;
	if(unit == "um" || unit == "µm" || unit == "υm") return 1e-3;
	if(unit == "mm") return 1.;
	MND_THROW("Unknown intrinsic resolution unit '{}'.", unit);
}

Measurements intrinsic_resolution(
	const nlohmann::json& doc,
	const transport::Config& geometry,
	unsigned charge
) {
	Measurements sigma {};
	const auto blocks = doc.find("covariance");
	if(blocks == doc.end() || blocks->empty()) return sigma;
	const auto& fallback = blocks->at("defaults").at("intrinsic");
	sigma.fill(fallback.at("value").get<double>() * length_scale(fallback.at("unit")));
	for(const auto& [key, block] : blocks->items()) {
		if(key == "defaults" || key == "detector_indices") continue;
		if(!mnd::Interval<double>::from(key).is_inside(charge)) continue;
		const auto intrinsic = block.find("intrinsic");
		if(intrinsic == block.end()) break;

		const auto& values = intrinsic->at("value");
		if(values.is_array() && values.empty()) break;
		const double scale = length_scale(intrinsic->at("unit"));
		if(values.is_string()) {
			const auto ion = values.get<std::string>();
			if(scale != 1e-3)
				ERROR("Referenced intrinsic resolutions for '{}' must use µm.", ion);
			for(size_t i = 0; i < transport::N; ++i) {
				const auto& plane = geometry.planes[i];
				const auto key_pair = fmt::format("pair {}", plane.pair + 1);
				const auto& positions = doc.at("values").at(key_pair).at("position");
				const auto found = std::find_if(positions.begin(), positions.end(),
					[&ion](const auto& entry) { return entry.at("ion") == ion; });
				if(found == positions.end())
					ERROR("Missing intrinsic resolution for '{}' in {}.", ion, key_pair);
				sigma[i] = found->at("resolution").at(plane.u ? "u" : "v").get<double>() * scale;
			}
		} else {
			if(!values.is_array() || values.size() != transport::N)
				ERROR("Expected {} intrinsic resolutions for charge interval '{}'.", transport::N, key);
			for(size_t i = 0; i < transport::N; ++i)
				sigma[i] = values.at(tracking_index(geometry.planes[i])).get<double>() * scale;
		}
		break;
	}
	if(!std::all_of(sigma.begin(), sigma.end(), [](double value) { return mnd::is_non_negative(value); }))
		ERROR("Expected finite nonnegative intrinsic resolutions for Z={}.", charge);
	return sigma;
}

unsigned complete_pairs(const Measurements& hits) {
	unsigned mask = 0;
	for(size_t pair = 0; pair < n_pairs; ++pair) {
		if(mnd::isfinite(hits[2*pair], hits[2*pair + 1]))
			mask |= 1U << pair;
	}
	return mask;
}

size_t common_track_count(const std::vector<Resonance>& channels) {
	const size_t count = channels.front().daughters.size();
	return std::all_of(channels.begin(), channels.end(), [count](const auto& r) {
		return r.daughters.size() == count;
	}) ? count : 0;
}
} // namespace

void HistConfig::add_options(CLI::App& app) {
	add_logged_option(app, "-o,--save", save, "Save the resulting canvases as one or more extensions.")
		->delimiter(',');
	add_logged_option(app, "-i,--info", info,
		"Sequence of strings, such that the output will be saved descending these directories in autosave.")
		->delimiter(',');
	add_logged_option(app, "--rho-binning", rho_binning, "Binning of the ρ-value, in mrad.")
		->delimiter(',');
	add_logged_flag(app, "--scaling", do_scaling,
		"Rescale reconstructed ρ using the vertex-based βγ estimate from physics.cc.");
	add_logged_flag(app, "--close-hit-merging", close_hit_merging,
		"Treat hits within 3 strip pitches as unresolved. Keep an unmerged reference from the same events.");
	add_logged_option(app, "--q-binning", q_binning, "Binning of the FOOT tracks' charge values.")
		->delimiter(',');
	add_logged_option(app, "--total-q-binning", all_q_binning,
		"Binning of the wholesome FOOT tracks' charge values. "
		"Done before any FOOT selection; events just need to pass SCI selection.")
		->delimiter(',');
	add_logged_option(app, "--theta-binning", theta_binning,
		"Binning of the θ values, in mrad. This represents the angle between heavy fragment and all the lighter ones.")
		->delimiter(',');
	add_logged_option(app, "--rho-tstyle", rho_style, "Configure the ROOT style of ρ-value 1D histogram.\n"
		"Arg[0]: font style.\nArg[1]: font width (in inches).\nArg[2]: true => show statistics box.")
		->delimiter(',');
	add_logged_option<DisplayDefault::No>(app, "-d,--distance", distance_cut,
		"Distance from vertex cut (all tracks must be below this threshold). Default no cut.")
		->check(CLI::Range(0.0, 10.0));
}

Histos::ThetaHistograms::ThetaHistograms(const HistConfig& cfg)
	: theta1_vs_theta2{"#theta(p_{1}, HI) [mrad]:#theta(p_{2}, HI) [mrad]@Traced by the FOOT",
		cfg.theta_binning, cfg.theta_binning},
	  rho_vs_opening{"#rho [mrad]:#theta(p_{1}, p_{2}) [mrad]@Traced by the FOOT",
		cfg.theta_binning, cfg.rho_binning} {}

Histos::RhoHistograms::RhoHistograms(const HistConfig& cfg) :
	generated{"((rho_generated)) Generated #rho [mrad]@Generated decays", kBlack, cfg.rho_binning},
	aperture{"((rho_aperture)) Generated #rho [mrad]@Three complete pairs per daughter", kBlue+1, cfg.rho_binning},
	resolved{"((rho_resolved)) Generated #rho [mrad]@Three complete pairs after merging", kOrange+7, cfg.rho_binning},
	unmerged_selected{"((rho_unmerged_selected)) Generated #rho [mrad]@Selected without merging", kGreen+3, cfg.rho_binning},
	selected{"((rho_selected)) Generated #rho [mrad]@Selected with configured detector model", kRed+1, cfg.rho_binning},
	unmerged_reco{"((rho_unmerged_reco)) Reconstructed #rho [mrad]@Selected without merging", kGreen+3, cfg.rho_binning} {}

Histos::Histos(const HistConfig& cfg, size_t track_count) :
	h1_track_mult{"Track multiplicity [unique tracks]@-1 means no FOOT in event.", kRed-1, 11, -1.5, 9.5},
	h1_foots_fired{"Number of detector pairs fired@0..=4", kBlue-1,
		n_pairs+1, -0.5, n_pairs+0.5},
	h2_q_vs_mult{"Track charge [Q]:Track multiplicity@Full FOOT system",
		10, -0.5, 9.5, 40, 0,8},
	h2_score_vs_mult{"Track score [a.u.]:Track multiplicity@Full FOOT system",
		10, -0.5, 9.5, 300, 0, 50},
	h1_foot_q{"FOOT Track Q [e]@Only SCI cuts, full data", 0xFF7C0A_c, cfg.all_q_binning},
	h1_track_q{"Track charge [Q]@Full FOOT system", HistConfig::fill, cfg.q_binning },
	h2_track_distance{"Track distances to vertex [mm]:Track Index [0,1,..N-1]@smaller x-axis means larger Q particle",
		track_count ? track_count : 10,
		-0.5,
		track_count ? track_count-0.5 : 9.5,
		600, 0, std::isfinite(cfg.distance_cut) ? (2*cfg.distance_cut): 30.0},
	h1_track_distance{"Track distances to common vertex [mm]", 0x99004c_c,
		200, 0, std::isfinite(cfg.distance_cut) ? (2*cfg.distance_cut): 5.0},
	h1_angle_ex{"((h1_angle_ex)) #rho [mrad]@#rho value", HistConfig::fill,
		cfg.rho_binning[0], cfg.rho_binning[1], cfg.rho_binning[2]
	},
	h2_vertex_z{"#rho [mrad]:Vertex z [mm]@Traced by the FOOT", 140, -80, 80,
		cfg.rho_binning[0], cfg.rho_binning[1], cfg.rho_binning[2]},
	h2_vertex_x{"#rho [mrad]:Vertex x [mm]@Traced by the FOOT", 140, -60, 60,
		cfg.rho_binning[0], cfg.rho_binning[1], cfg.rho_binning[2]},
	h2_nlayers_hit{"N layers hit in a track:Track Index [0,1,..N-1]@Full FOOT system, smaller x-axis means larger Q particle",
		10, -0.5, 9.5,   n_pairs, 0.5, n_pairs+0.5 },
	h2_rho_vs_theta{"#rho [mrad]:#theta(p,HI) [mrad]@Traced by the FOOT",
		cfg.theta_binning[0], cfg.theta_binning[1], cfg.theta_binning[2],
		cfg.rho_binning[0], cfg.rho_binning[1], cfg.rho_binning[2]},
	rho(cfg)
{
	if(std::isfinite(cfg.distance_cut) && track_count) h1_track_mult.AppendToTitle(" 0 means event not viable.");
}

Analysis::Analysis(const transport::Config& geometry,
	const HistConfig& cfg, const std::vector<Resonance>& channels, const nlohmann::json& covariance,
	BeamReference reference)
	: h(cfg, std::isfinite(cfg.distance_cut) ? common_track_count(channels) : 0),
	config(cfg),
	beam(reference),
	beta_gamma(phy::BetaGamma(beam.ion,
		phy::EKin_t{beam.entrance_energy - mnd::assume::s2::loss_in_target/2})
	),
	merge_distance(3 * geometry.effective_pitch_mm)
{
	if(!mnd::is_positive(beta_gamma) || (cfg.do_scaling && beam.entrance_energy <= mnd::assume::s2::loss_in_target))
		ERROR("Invalid reference beam energy for the target correction.");
	const auto blocks = covariance.find("covariance");
	
	if(blocks != covariance.end() && blocks->contains("detector_indices")) {
		const auto indices = blocks->at("detector_indices").get<std::array<u32, transport::N>>();
		for(size_t i = 0; i < transport::N; ++i) {
			if(indices[tracking_index(geometry.planes[i])] != i)
				ERROR("FOOT covariance detector_indices does not match the telescope geometry.");
		}
	}
	for(const auto& channel : channels)
		for(const auto& daughter : channel.daughters)
			if(intrinsic.find(daughter.Z) == intrinsic.end())
				intrinsic.emplace(daughter.Z, intrinsic_resolution(covariance, geometry, daughter.Z));
	if(std::any_of(channels.begin(), channels.end(), [](const auto& r) { return r.daughters.size() == 3; }))
		h.theta.emplace(cfg);

	if(cfg.do_scaling) {
		h.h1_angle_ex.AppendToAxisTitle(" (beta corrected)");
		for(auto* hist : {&h.h2_vertex_x, &h.h2_vertex_z, &h.h2_rho_vs_theta}) {
			auto* axis = (*hist)->GetYaxis();
			axis->SetTitle(Form("%s (beta corrected)", axis->GetTitle()));
		}
		if(h.theta) {
			auto* axis = h.theta->rho_vs_opening->GetYaxis();
			axis->SetTitle(Form("%s (beta corrected)", axis->GetTitle()));
		}
	}

	Eigen::Matrix<double, transport::N, 4> design;
	for(size_t i = 0; i < geometry.planes.size(); ++i) {
		const auto& p = geometry.planes[i];
		design.row(i) << p.a, p.a*p.z_mm, p.b, p.b*p.z_mm;
	}

	// Zero unused rows so all three- and four-pair fits have the same cache shape.
	for(unsigned mask = 0; mask < fits.size(); ++mask) {
		if(std::bitset<n_pairs>(mask).count() < n_pairs - 1) continue;
		auto subset = design;
		for(size_t i = 0; i < transport::N; ++i)
			if(!(mask & (1U << (i/2)))) subset.row(i).setZero();

		const auto qr = subset.colPivHouseholderQr();
		if(qr.rank() != 4) ERROR("Degenerate FOOT telescope geometry for pair mask {}.", mask);
		fits[mask] = qr.solve(Eigen::Matrix<double, transport::N, transport::N>::Identity());
	}
}

void Analysis::record(const ReactionEvent& e) {
	if(!std::isfinite(e.truth_rho)) {
		h.h1_foots_fired.Fill(0);
		h.h1_track_mult.Fill(0);
		return;
	}

	const double truth_rho = config.do_scaling ? e.truth_rho * e.mother_beta_gamma / beta_gamma : e.truth_rho;
	h.rho.generated.Fill(truth_rho);

	auto hits = e.measurements;
	Measurements fired;
	fired.fill(NAN);
	for(size_t i = 0; i < hits.size(); ++i) {
		const auto& sigma = intrinsic.at(e.channel->daughters[i].Z);
		for(size_t plane = 0; plane < transport::N; ++plane) {
			auto& hit = hits[i][plane];
			if(!std::isfinite(hit)) continue;
			fired[plane] = 0.;

			// Add zero-mean Gaussian readout noise.
			if(sigma[plane] > 0) hit += G4RandGauss::shoot(0., sigma[plane]);
		}
	}
	h.h1_foots_fired.Fill(std::bitset<n_pairs>(complete_pairs(fired)).count());

	struct Reconstruction {
		std::vector<Line3D> lines;
		std::vector<size_t> indices, ranks;
		mnd::geom::Point3D vertex = mnd::geom::Point3D::null;
		double rho = NAN;
	};

	auto reconstruct = [&](const std::vector<Measurements>& measurements)
		-> Reconstruction
	{
		Reconstruction result;
		for(size_t i = 0; i < measurements.size(); ++i) {
			const auto& track = measurements[i];
			const auto mask = complete_pairs(track);
			const auto rank = std::bitset<n_pairs>(mask).count();
			if(rank < n_pairs - 1) continue;

			Eigen::Matrix<double, transport::N, 1> valid = Eigen::Matrix<double, transport::N, 1>::Zero();
			for(size_t plane = 0; plane < transport::N; ++plane)
				if(mask & (1U << (plane/2))) valid(plane) = track[plane];

			const Eigen::Vector4d t = fits[mask] * valid;
			result.lines.emplace_back(t[0], t[1], t[2], t[3]);
			result.indices.push_back(i);
			result.ranks.push_back(rank);
		}
		if(result.lines.size() != e.channel->daughters.size()) return result;

		result.vertex = mnd::geom::FindVertex(result.lines);
		if(result.vertex.is_null()) return result;
		if(std::isfinite(config.distance_cut) &&
			!std::all_of(result.lines.begin(), result.lines.end(), [&](const auto& line) {
				return line.DistanceTo(result.vertex) <= config.distance_cut;
			})) return result;

		result.rho = phy::rho(phy::RhoExpressionType::p, e.channel->daughters, result.lines);
		if(config.do_scaling) {
			const double depth = std::clamp(result.vertex.z, -beam.target_thickness, 0.) + beam.target_thickness;
			const double x = mnd::clamp(result.vertex.x, mnd::assume::s2::x_bound);
			const double energy = beam.entrance_energy - mnd::assume::s2::loss_in_target * depth/beam.target_thickness
				+ mnd::assume::s2::e_dispersion[0] + mnd::assume::s2::e_dispersion[1] * (x - beam.mean_x);
			result.rho *= phy::BetaGamma(beam.ion, phy::EKin_t{energy}) / beta_gamma;
		}
		return result;
	};

	auto selected = reconstruct(hits);
	const auto daughters = e.channel->daughters.size();
	if(selected.lines.size() == daughters) h.rho.aperture.Fill(truth_rho);
	if(std::isfinite(selected.rho)) {
		h.rho.unmerged_selected.Fill(truth_rho);
		h.rho.unmerged_reco.Fill(selected.rho);
	}
	if(config.close_hit_merging) {
		// A merged cluster supplies no individually attributable hit for either daughter.
		bool merged = false;
		for(size_t plane = 0; plane < transport::N; ++plane)
			for(size_t i = 0; i < hits.size(); ++i)
				for(size_t j = i + 1; j < hits.size(); ++j)
					if(std::abs(e.measurements[i][plane] - e.measurements[j][plane]) < merge_distance) {
						hits[i][plane] = hits[j][plane] = NAN;
						merged = true;
					}
		if(merged) selected = reconstruct(hits);
	}
	if(selected.lines.size() == daughters) h.rho.resolved.Fill(truth_rho);

	const auto track_count = selected.lines.size();
	for(auto i : selected.indices)
		h.h1_foot_q.Fill(e.channel->daughters[i].Z);
	h.h1_track_mult.Fill(std::isfinite(config.distance_cut) && !std::isfinite(selected.rho) ? 0 : track_count);
	if(!std::isfinite(selected.rho)) return;

	h.rho.selected.Fill(truth_rho);
	h.h1_angle_ex.Fill(selected.rho);
	h.h2_vertex_z.Fill(selected.vertex.z, selected.rho);
	h.h2_vertex_x.Fill(selected.vertex.x, selected.rho);
	std::vector<double> proton_angles;
	for(size_t i = 0; i < track_count; ++i) {
		const double distance = selected.lines[i].DistanceTo(selected.vertex);
		const auto charge = e.channel->daughters[selected.indices[i]].Z;
		h.h1_track_distance.Fill(distance);
		h.h2_track_distance.Fill(i, distance);
		h.h2_nlayers_hit.Fill(i, selected.ranks[i]);
		h.h1_track_q.Fill(charge);
		h.h2_q_vs_mult.Fill(track_count, charge);
		if(i) {
			proton_angles.push_back(phy::MRAD_CVT * selected.lines[i].AngleRelativeTo(selected.lines.front()));
			h.h2_rho_vs_theta.Fill(proton_angles.back(), selected.rho);
		}
	}
	if(h.theta && proton_angles.size() == 2) {
		h.theta->theta1_vs_theta2.Fill(proton_angles[1], proton_angles[0]);
		h.theta->rho_vs_opening.Fill(phy::MRAD_CVT * selected.lines[1].AngleRelativeTo(selected.lines[2]), selected.rho);
	}
}

void Analysis::write() {
	TCanvas cm("Multp", "Different tracks and extra info", 2150, 1400);
	cm.Divide(3,2);
	cm.cd(1); h.h2_q_vs_mult.Draw("COLZ"); gPad->SetLogz();
	cm.cd(2); h.h2_track_distance.Draw("COLZ"); gPad->SetLogz();
	// Truth-associated tracks have no reconstruction score.
	cm.cd(3); h.h2_score_vs_mult.Draw("COLZ"); gPad->SetLogz();
	cm.cd(4); h.h1_track_mult.Draw(); gPad->SetLogy();
	cm.cd(5); h.h2_nlayers_hit.Draw("COLZ"); gPad->SetLogz();
	cm.cd(6); h.h1_foots_fired.Draw(); gPad->SetLogy();

	const double rho_to_mev = phy::mp * phy::nuc::c * phy::nuc::c / 2 *
		beta_gamma * beta_gamma / (phy::MRAD_CVT * phy::MRAD_CVT);
	const auto to_energy = [rho_to_mev](double angle) { return rho_to_mev * angle * angle; };
	const auto to_angle = [rho_to_mev](double energy) { return sqrt(energy / rho_to_mev); };
	TCanvas ct("Physics", "Recognized tracks and angles", 2150, 1400);
	ct.Divide(2,2);
	ct.cd(1); h.h2_rho_vs_theta.Draw("COLZ");
	ct.cd(2); h.h2_vertex_x.Draw<TH2P::Y>(to_energy, to_angle, "Q_{#perp}  [MeV]", "COLZ");
	ct.cd(3); h.h1_angle_ex.Draw(to_energy, to_angle, "Q_{#perp}  [MeV]", "HIST");
	h.h1_angle_ex->SetStats(std::get<2>(config.rho_style));
	gPad->Update();
	if(auto* title = dynamic_cast<TPaveText*>(gPad->GetPrimitive("title")); title) {
		title->SetTextFont(std::get<0>(config.rho_style));
		title->SetTextSize(std::get<1>(config.rho_style));
		title->SetBorderSize(6);
		title->SetShadowColor((0x343434_c).GetColorCode());
	}
	ct.cd(4); h.h2_vertex_z.Draw<TH2P::Y>(to_energy, to_angle, "Q_{#perp}  [MeV]", "COLZ");

	TCanvas ct2("Physics2", "Recognized tracks and more", 2150, 1400);
	ct2.Divide(2,2);
	ct2.cd(1); h.h1_foot_q.Draw();
	ct2.cd(2); h.h2_track_distance.Draw("COLZ");
	ct2.cd(3); h.h1_track_q.Draw();
	ct2.cd(4); h.h1_track_distance.Draw();

	std::optional<TCanvas> ct3;
	if(h.theta) {
		ct3.emplace("Physics3", "Angles correction", 1900, 1600);
		ct3->Divide(2,1);
		ct3->cd(1); h.theta->theta1_vs_theta2.Draw("COLZ");
		ct3->cd(2); h.theta->rho_vs_opening.Draw("COLZ");
	}


	auto draw_counts = [&] {
		auto* legend = new TLegend(0.5, 0.63, 0.89, 0.89);
		legend->SetBit(kCanDelete);
		auto draw = [&](TH1P& count, Color_t color, const char* label, const char* option) {
			count->SetFillStyle(0);
			count->SetStats(false);
			count->SetLineColor(color);
			count.Draw(option);
			legend->AddEntry(&count.h, label, "l");
		};
		draw(h.rho.generated, kBlack, "Generated", "HIST");
		draw(h.rho.aperture, kBlue+1, "Inside aperture", "HIST SAME");
		draw(h.rho.unmerged_selected, kGreen+3, "Selected without merging", "HIST SAME");
		if(config.close_hit_merging) {
			draw(h.rho.resolved, kOrange+7, "Resolved after merging", "HIST SAME");
			draw(h.rho.selected, kRed+1, "Selected with merging", "HIST SAME");
		}
		legend->Draw();
	};

	TCanvas acceptance("Acceptance", "FOOT acceptance versus generated rho", 1600, 900);
	acceptance.Divide(2, 1);
	acceptance.cd(1);
	draw_counts();
	acceptance.cd(2);
	TH1P aperture_eff{"((aperture_eff)) Generated #rho [mrad]", kBlue+1, config.rho_binning};
	TH1P unmerged_eff{"((unmerged_eff)) Generated #rho [mrad]", kGreen+3, config.rho_binning};
	TH1P resolved_eff{"((resolved_eff)) Generated #rho [mrad]", kOrange+7, config.rho_binning};
	TH1P selected_eff{"((selected_eff)) Generated #rho [mrad]", kRed+1, config.rho_binning};
	auto draw_efficiency = [&](TH1P& efficiency, const TH1P& passed, const char* option) {
		efficiency->Divide(&passed.h, &h.rho.generated.h, 1., 1., "B");
		efficiency->SetLineColor(passed->GetLineColor());
		efficiency->SetMarkerColor(passed->GetLineColor());
		efficiency->SetStats(false);
		efficiency.Draw(option);
	};
	aperture_eff->SetMaximum(1.05);
	aperture_eff->SetMinimum(0.);
	aperture_eff->GetYaxis()->SetTitle("Survival fraction");
	draw_efficiency(aperture_eff, h.rho.aperture, "E1");
	draw_efficiency(unmerged_eff, h.rho.unmerged_selected, "E1 SAME");
	if(config.close_hit_merging) {
		draw_efficiency(resolved_eff, h.rho.resolved, "E1 SAME");
		draw_efficiency(selected_eff, h.rho.selected, "E1 SAME");
	}

	TH1P merged_reco{"((rho_merged_reco)) Reconstructed #rho [mrad]", kRed+1, config.rho_binning};
	if(config.close_hit_merging) merged_reco->Add(&h.h1_angle_ex.h);
	for(auto* hist : {&h.rho.unmerged_reco, &merged_reco}) {
		hist->h.SetFillStyle(0);
		hist->h.SetStats(false);
	}
	h.rho.unmerged_reco->SetLineColor(kGreen+3);
	merged_reco->SetLineColor(kRed+1);
	const double peak = std::max(h.rho.unmerged_reco->GetMaximum(), merged_reco->GetMaximum());
	if(peak > 0) h.rho.unmerged_reco->SetMaximum(1.05 * peak);
	auto draw_reco = [&] {
		auto* legend = new TLegend(0.58, 0.74, 0.89, 0.89);
		legend->SetBit(kCanDelete);
		h.rho.unmerged_reco.Draw("HIST");
		legend->AddEntry(&h.rho.unmerged_reco.h, "Without merging", "l");
		if(config.close_hit_merging) {
			merged_reco.Draw("HIST SAME");
			legend->AddEntry(&merged_reco.h, "With merging", "l");
		}
		legend->Draw();
	};

	std::optional<TCanvas> comparison;
	if(config.close_hit_merging) {
		comparison.emplace("MergingComparison", "Reconstructed rho on the same events", 1200, 850);
		comparison->cd();
		draw_reco();
	}

	TCanvas rho_canvas("rho", "Generated and reconstructed rho", 1600, 900);
	rho_canvas.Divide(2, 1);
	rho_canvas.cd(1);
	draw_counts();
	rho_canvas.cd(2);
	draw_reco();

	fmt::println("FOOT acceptance counts  generated {:.0f}, aperture {:.0f}, resolved {:.0f}, selected without merging {:.0f}, selected {:.0f}",
		h.rho.generated->GetEntries(), h.rho.aperture->GetEntries(), h.rho.resolved->GetEntries(),
		h.rho.unmerged_selected->GetEntries(), h.rho.selected->GetEntries());

	canvas::save_all<canvas::Exe>(config.save, mnd::to_views(config.info), { "simulated"sv } );
	// The histograms own the axis mappings. ROOT's global list only needs them while drawing.
	for(auto* hist : std::array<TH1*, 3>{&h.h2_vertex_x.h, &h.h1_angle_ex.h, &h.h2_vertex_z.h}) {
		for(auto* obj : *hist->GetListOfFunctions()) {
			if(auto* mapping = dynamic_cast<TF1*>(obj)) mapping->AddToGlobalList(false);
		}
	}
}
