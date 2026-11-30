#include "TFOOTHitCont.h"

#include "monad/monad.hxx"
#include "util/FTrack.h"
#include "util/JSONParser.h"
#include "util/Geometry.h"
#include "util/FloatHacks.hxx"
#include "util/TextUtils.h"
#include "util/EigenFormatting.hxx"

#include "TParameter.h"
#include "magic_enum/magic_enum.hpp"
#include "util/json_struct_def.hh"
#include <algorithm>
#include <cmath>
#include <memory>
#include <ostream>

using json = nlohmann::json;

static nlohmann::json setup {};
static std::array<FOOTQCov, RNFOOTHit::N_PAIRS> cov_setup;
static FOOTBoxParam _box {};

// Used by TFOOTHitProc after TFOOTHitCont::Init() has loaded the config.
CovarianceMatrixSequence<RNFOOTHit::N_PAIRS> g_foot_cov;

// Local container, the setup file gets parsed into here..
static SCovarianceMatrixSequence g_foot_scov;

double g_expert_target_z {};

/* In general for generic Eigen formatting, implementing this fmt:: DSL is too much of
 * a struggle.. I legit do not know how to do it. So now just keep it for the cov matrix.*/
template<> struct fmt::formatter<
	CovarianceMatrix<FLayerInfo::EntryXYUnderlyingType, 2*RNFOOTHit::N_PAIRS>
> : fmt::formatter<double> {
	using Matrix = CovarianceMatrix<FLayerInfo::EntryXYUnderlyingType, 2*RNFOOTHit::N_PAIRS>;

	template<typename Context>
	auto format(const Matrix& matrix, Context& ctx) const {
		auto out = ctx.out();
		for(Eigen::Index row = 0; row < matrix.rows(); ++row) {
			if(row != 0) out = fmt::format_to(out, "\n");
			for(Eigen::Index col = 0; col < matrix.cols(); ++col) {
				if(col != 0) out = fmt::format_to(out, "  ");
				ctx.advance_to(out);
				out = fmt::formatter<double>::format(matrix(row, col), ctx);
			}
		}
		return out;
	}
};

bool RNFOOTPair::HasDataX() const noexcept {
    return mnd::get_bit<_DATA_PRESENT_BITINDEX>(zx);
}
bool RNFOOTPair::HasDataY() const noexcept {
    return mnd::get_bit<_DATA_PRESENT_BITINDEX>(zy);
}
bool RNFOOTPair::HasData() const noexcept {
	return HasDataX() && HasDataY();
}

u32 RNFOOTHit::DataPresentCount() const noexcept {
	u32 sum = 0;
	mnd::static_for_each(pair, [&](const RNFOOTPair& fp) {
		sum += static_cast<u32>(fp.HasData());
	});
    return sum;
}
bool RNFOOTHit::HasData() const noexcept {
    return DataPresentCount() == pair.size();
}

TFOOTHitCont::TFOOTHitCont() : TContainer("FOOT") {}

RNFOOTTrack::RNFOOTTrack (
	const std::array<double, 2>& xline,
	const std::array<double, 2>& yline,
	double Q_,
	double score_,
	std::size_t n_
#ifdef MND_FOOTTRACK_DEBUG
		,
		const std::array<double, N_PAIRS>& u_,
		const std::array<double, N_PAIRS>& v_,
		const std::array<double, N_PAIRS>& zx_,
		const std::array<double, N_PAIRS>& zy_,
		const std::array<double, N_PAIRS>& qx_,
		const std::array<double, N_PAIRS>& qy_,
		const std::array<double, N_PAIRS>& e0_x_,
		const std::array<double, N_PAIRS>& delta_x_,
		const std::array<u32,    N_PAIRS>& c0_x_,
		const std::array<double, N_PAIRS>& e0_y_,
		const std::array<double, N_PAIRS>& delta_y_,
		const std::array<u32,    N_PAIRS>& c0_y_
#endif
) : x0(xline[0]), ax(xline[1]), y0(yline[0]), ay(yline[1]),
	Q(Q_), score(score_), n(n_)
#ifdef MND_FOOTTRACK_DEBUG
		,
		_u(u_),
		_v(v_),
		_zx(zx_),
		_zy(zy_),
		_qx(qx_),
		_qy(qy_),
		_e0_x(e0_x_),
		_delta_x(delta_x_),
		_c0_x(c0_x_),
		_e0_y(e0_y_),
		_delta_y(delta_y_),
		_c0_y(c0_y_)
#endif
{}

u32 RNFOOTTrack::LayerMask() const noexcept {
	return (u32)mnd::get_low_bits<RNFOOTHit::N_PAIRS>(score);
}

/* Ok, hacks. Usually two tracks compare equal if their geometry is the same.
 * We can trust it's almost impossible for two distinct tracks to have exactly the same geometry.
 * Then this minimizes to comparison of 4 doubles. As long as we don't fuck around with the member order! */
bool operator==(const RNFOOTTrack& l, const RNFOOTTrack& r) noexcept {
#ifdef MND_HAS_INTEL_INTRIN
	const __m256d a = _mm256_loadu_pd(&l.x0);
	const __m256d b = _mm256_loadu_pd(&r.x0);
	const __m256d cmp = _mm256_cmp_pd(a, b, _CMP_EQ_OQ); // ordered comparison

	return _mm256_movemask_pd(cmp) == 0xf;
#else
	return l.x0 == r.x0 &&
	       l.y0 == r.y0 &&
	       l.ax == r.ax &&
	       l.ay == r.ay;
#endif
}

constexpr static u32 NP = RNFOOTHit::N_PAIRS;

TrackingGeometry<NP> tg_from_stg(const STrackingGeometry& stg) {
	TrackingGeometry<NP> result {};

	for(u32 i = 0; i < NP; ++i) {
		const auto& saved = stg.layer[i];
		auto& layer = result.layer[i];
		
		for(Eigen::Index row = 0; row < 2; ++row) {
			for(Eigen::Index col = 0; col < 4; ++col)
				layer.A(row, col) = saved.A[4 * row + col];
			layer.dxy(row) = saved.dxy[row];
			layer.z(row) = saved.z[row];
		}
	}

	result.init();
	return result;
}

std::ostream& operator<<(std::ostream& os, const SCovarianceMatrix& entry) {
	os << '(' << entry.interval[0] << ", " << entry.interval[1] << "): ";
	const auto& covariance = entry.scattering_covariance;
	const int first_col = covariance.GetColLwb();
	const int last_col = covariance.GetColUpb();
	for(int row = covariance.GetRowLwb(); row <= covariance.GetRowUpb(); ++row) {
		os << '\n';
		for(int col = first_col; col <= last_col; ++col) {
			if(col != first_col) os << "  ";
			os << covariance(row, col);
		}
	}
	os << '\n' << "intrinsic: "
	   << fmt::format("{::.4g} [{}]", entry.intrinsic, magic_enum::enum_name(entry.unit));
	return os;
}

std::ostream& operator<<(std::ostream& os, const SCovarianceMatrixSequence& entries) {
	for(auto it = entries.per_charge.begin(); it != entries.per_charge.end(); ++it) {
		if(it != entries.per_charge.begin()) os << "\n\n";
		os << *it;
	}
	os << '\n' << "default intrinsic resolution: "
	   << fmt::format("{:.4g} [{}]\n", entries.default_intrinsic,
		magic_enum::enum_name(entries.default_intrinsic_unit));
	os << fmt::format("detector_indices (tracking row to Cal FOOT index): {}",
		entries.detector_indices);
	return os;
}

namespace {

using FT = typename FLayerInfo::EntryXYUnderlyingType;
constexpr int N_MEASUREMENTS = static_cast<int>(2 * NP);
using Cov = CovarianceMatrix<FT, N_MEASUREMENTS>;
using RootMatrix = CovarianceMatrix<double, N_MEASUREMENTS, Eigen::RowMajor>;
using Resolutions = std::array<f64, N_MEASUREMENTS>;

LengthSiUnit parse_length_unit(const json& value, std::string_view context) {
	const auto& name = value.get_ref<const std::string&>();
	const auto unit = magic_enum::enum_cast<LengthSiUnit>(name);
	if(!unit) {
		// Maybe "um" got passed as "υm" with micron greek letter.
		if(name == "υm")
			return LengthSiUnit::um;
		else
			MND_THROW("Unknown intrinsic resolution unit '{}' for {}. Expected one of: {}",
				name, context, magic_enum::enum_names<LengthSiUnit>());
	}
	return *unit;
}

f64 length_scale_to_mm(LengthSiUnit unit) {
	switch(unit) {
		case LengthSiUnit::mm: return 1.0;
		case LengthSiUnit::um: return 1e-3;
		case LengthSiUnit::nm: return 1e-6;
	}
	MND_THROW("Unknown intrinsic resolution unit: {}.", static_cast<i32>(unit));
}

SCovarianceMatrixSequence parse_covariance_setup(
	const json& config,
	const json& full_config,
	const std::string& file_name // only used for debug information
) {
	if(!config.is_object())
		MND_THROW("Expected a covariance object in '{}'.", file_name);

	SCovarianceMatrixSequence result;
	if(config.empty()) // Could be empty, in this case just hand-out an empty sequence.
		return result;

	try {
		const auto& defaults = config.at("defaults").at("intrinsic");

		result.default_intrinsic = defaults.at("value").get<f64>();
		result.default_intrinsic_unit = parse_length_unit(defaults.at("unit"), file_name);
		result.detector_indices = config.at("detector_indices").get<decltype(result.detector_indices)>();
	} catch(const json::exception& e) {
		MND_THROW("Invalid covariance metadata in '{}': {}", file_name, e.what());
	}

	if(!std::isfinite(result.default_intrinsic) || result.default_intrinsic < 0)
		MND_THROW("Expected a finite, nonnegative default intrinsic resolution in '{}'.", file_name);

	for(const auto& [key, value] : config.items()) {
		if(key == "defaults" || key == "detector_indices") continue;
		
		const auto context = fmt::format("charge interval '{}' in '{}'", key, file_name); // Debug string.
		[[maybe_unused]] const char* field = "scattering"; // Debug status, exception will output where.
		try {
			const auto& scattering = value.at("scattering");
			
			if(!scattering.is_array() || scattering.size() != N_MEASUREMENTS ||
				!std::all_of(scattering.begin(), scattering.end(), [](const auto& row) {
					return row.is_array() && row.size() == N_MEASUREMENTS;
				})
			) MND_THROW("Expected a {}x{} scattering matrix for {}.",
				N_MEASUREMENTS, N_MEASUREMENTS, context);

			const auto rows = scattering.get<std::array<Resolutions, N_MEASUREMENTS>>();
			RootMatrix matrix {};
			
			for(int row = 0; row < N_MEASUREMENTS; ++row)
				for(int col = 0; col < N_MEASUREMENTS; ++col)
					matrix(row, col) = rows[row][col];

			if(!matrix.allFinite() || matrix != matrix.transpose())
				MND_THROW("Expected a finite, symmetric scattering matrix for {}.", context);

			auto& entry = result.per_charge.emplace_back(
				mnd::Interval<f64>::from(key).array(),
				TMatrixDSym(N_MEASUREMENTS, matrix.data())
			);

			entry.intrinsic.fill(result.default_intrinsic);
			entry.unit = result.default_intrinsic_unit;

			const auto intrinsic = value.find("intrinsic");
			if(intrinsic == value.end()) continue;

			field = "intrinsic.value";
			const auto& sigmas = intrinsic->at("value");
			if(sigmas.is_string()) {
				const auto& ion = sigmas.get_ref<const std::string&>();

				field = "intrinsic.unit";
				entry.unit = parse_length_unit(intrinsic->at("unit"), context);
				if(entry.unit != LengthSiUnit::um)
					MND_THROW("Referenced intrinsic resolutions for ion '{}' must use um for {}.",
						ion, context);

				field = "intrinsic.value";
				const auto& pairs = full_config.at("values");
				for(u32 pair = 0; pair < NP; ++pair) {
					const auto pair_key = fmt::format("pair {}", pair + 1);
					const auto& positions = pairs.at(pair_key).at("position");
					const auto found = std::find_if(positions.begin(), positions.end(),
						[&ion](const json& position) { return position.at("ion") == ion; });
					
					if(found == positions.end())
						MND_THROW("Missing intrinsic resolution (key: '{}') for ion '{}' in {} for {}.",
							field, ion, pair_key, context);

					const auto& resolution = found->at("resolution");
					entry.intrinsic[2 * pair] = resolution.at("u").get<f64>();
					entry.intrinsic[2 * pair + 1] = resolution.at("v").get<f64>();
				}
				continue;
			}

			if(!sigmas.is_array() || (!sigmas.empty() && sigmas.size() != N_MEASUREMENTS))
				MND_THROW("Expected {} to be an empty array or an array of {} resolutions for {}.",
					field, N_MEASUREMENTS, context);
			if(sigmas.empty()) continue;

			entry.intrinsic = sigmas.get<Resolutions>();
			field = "intrinsic.unit";
			entry.unit = parse_length_unit(intrinsic->at("unit"), context);
		} catch(const json::exception& e) {
			MND_THROW("Invalid {} for {}: {}", field, context, e.what());
		}
	}
	return result;
}

} // namespace

CovarianceMatrixSequence<NP> cov_from_scov(const SCovarianceMatrixSequence& scm) {
	CovarianceMatrixSequence<NP> result;
	for(const auto& item : scm.per_charge) {
		const auto interval = mnd::Interval{item.interval};
		const auto& scattering = item.scattering_covariance;
		if(!scattering.IsValid() || scattering.GetNrows() != N_MEASUREMENTS ||
			scattering.GetNcols() != N_MEASUREMENTS)
			MND_THROW("Expected a valid {}x{} scattering covariance for charge interval {}.",
				N_MEASUREMENTS, N_MEASUREMENTS, interval);

		Cov matrix = Eigen::Map<const RootMatrix>(scattering.GetMatrixArray()).cast<FT>();
		const auto scale = length_scale_to_mm(item.unit);
		for(int i = 0; i < N_MEASUREMENTS; ++i) {
			const FT sigma = item.intrinsic[i] * scale;
			if(!std::isfinite(sigma) || sigma < 0)
				MND_THROW("Invalid intrinsic resolution at tracking row {} for charge interval {}.", i, interval);
			matrix(i, i) += sigma * sigma;
		}
		result.push_back(interval, std::move(matrix));
	}
	return result;
}

std::unique_ptr<
	Eigen::Matrix<double, 2,2>
> FOOTQCov::matrix() const noexcept {
	const double sdr = corr*sd*sr;
	auto m = std::make_unique<Eigen::Matrix<double, 2, 2>>();
	*m << sd*sd, sdr,
	      sdr,   sr*sr;
	return m;
}

void TFOOTHitCont::Init(TDictInfo info) {
	auto it = info.find("Setup");
	if(it == info.end())
		ERROR("Setup key not found for info ({}) passed to TFOOTHitCont.\n", mnd::type_name<TDictInfo>());
	const std::string& file_name = it->second;
	
	setup = ParseJSON(file_name);
	setup["file_name"] = file_name;
	
	if(!setup.contains("box")) ERROR("'box' key not found in JSON file: {}\n", file_name);
	UNROLL_JSON_PARAM(_box, setup["box"], 7);

	/* Single global to be shipped over to TFRSHitProc */
	g_expert_target_z = _box.GetTargetZ();

	constexpr const char* cv_key = "Covariance Setup";

	if(it = info.find(cv_key); it != info.end()) {
		const auto j = ParseJSON(it->second);
		auto jit = j.find("values");
		if(jit != j.end()) {
			for(const auto& [k,v]: jit->items()) {
				const auto s = mnd::split_view(k);
				/* Try to convert whatever is s.back() to an index-1. If it throws, propagates
				 * all the way to termination with the message. Is fine. */
				u32 n = mnd::stou(s.back()).unwrap(
					fmt::format("Could not convert '{}' to u32.", s.back()) )
					-1;
				if(n >= N_PAIRS) {
					WARN("Passed in {} index for pair, is not < N_PAIRS={}. Ignored.", n, N_PAIRS);
					continue;
				}
				auto& item = cov_setup[n];
				if(v.contains("charge")) {
					UNROLL_JSON_PARAM(item, v.at("charge"), 2);
				}
			}
		}

		jit = j.find("covariance");
		if(jit != j.end())
			g_foot_scov = parse_covariance_setup(*jit, j, it->second);
	} else {
		WARN("'{}' key not found for info ({}) passed to TFOOTHitCont::Init(). Not a problem. "
			"Will just use all the defaulted values: {}\n", cv_key,
			mnd::type_name<TDictInfo>(), cov_setup.back());
	}
	g_foot_cov = cov_from_scov(g_foot_scov);

	if(g_foot_cov.size() != 0)
		WARN("Covariance matrices for the fit ({}) :\n{:n: .6e}\n", 
			styled("result of both scattering covariance (offdiag + diag) and detector specific resultion (diag)",
				fmt::emphasis::bold),
			mnd::upcast(g_foot_cov));
}

using FOOTParams = std::array<FOOTParam, 2>;
using QCovs = std::array<FOOTQCov, RNFOOTHit::N_PAIRS>;

using A3 = std::array<double,3>;
template<> void Add(FOOTParams&, const FOOTParams&) {}
template<> void Add(QCovs&, const QCovs&) {}
template<> void Add(A3&, const A3& ) {}

void TFOOTHitCont::Setup() {
	h1_qtrack = RegisterObject<TH1I>("h1_qtrack", "Charge (Q) of recognized tracks",
		100, 0, 8);
	h1_track_nsampled = RegisterObject<TH1I>("h1_qtrack_nsampled", "Points sampled (N) in the track",
		12, -0.5, 5.5);
	diff_heavy_frag_vs_upstream = RegisterObject<TH1I>("diff_heavy_frag_vs_upstream",
		"Distance heaviest fragment track to TPC track;d [mm]", 500, 0.0, 5);
	
	box = RegisterObject<FOOTBoxParam>("box", _box);
	setupName = RegisterObject<std::string>("distinctup_file", mnd::noop_fn<std::string>(), setup["file_name"].get_ref<const std::string&>());
	geometry = RegisterObject<STrackingGeometry>("geometry", mnd::noop_fn<STrackingGeometry>(), STrackingGeometry{});
	scov = RegisterObject<SCovarianceMatrixSequence>("covariance", mnd::noop_fn<SCovarianceMatrixSequence>(), g_foot_scov);
	qcov = RegisterObject<QCovs>("qcov", cov_setup); // copy ctor

	cost_coeff = RegisterObject<A3>("cost_coeff", {}); // filled by Proc ctor
	max_cost = RegisterObject<TParameter<double>>("max_cost", mnd::noop_fn<TParameter<double>>(), NAN); // filled by Proc ctor
	max_cost_f = RegisterObject<TParameter<double>>("max_cost_f", mnd::noop_fn<TParameter<double>>(), NAN); // filled by Proc ctor

	/* TFOOTHitCont cannot know ahead of time which FOOT will get put into which position,
	 * for the tracking. It's the Proc which decides that.
	 * Therefore, we allocate the `foot_param` objects here, but leave them defaulted.
	 * The TFOOTHitProc ctor will fill the rest. */

	for(u32 i=0; i<N_PAIRS; ++i) {
		foot_param[i] = RegisterObject<FOOTParams>(Form("%u_setup", i), {});
	#ifdef MND_FOOTTRACK_DEBUG

	#define REGISTER_HISTOS(LABEL) \
		LABEL.h1_diff_q[i] = RegisterObject<TH1I>(Form("%s_h1_diff_q_%u", #LABEL, i), \
			Form("Innovation difference dq [e] after layer %u", i), 400,-2,2); \
		LABEL.h1_diff_r[i] = RegisterObject<TH1I>(Form("%s_h1_diff_r_%u", #LABEL, i), \
			Form("Innovation difference |dr| [mm] after layer %u", i), 1000,0,2); \
		LABEL.h1_diff_t[i] = RegisterObject<TH1I>(Form("%s_h1_diff_t_%u", #LABEL, i), \
			Form("Projected track's matching to upstream at target [mm] after layer %u", i), 500,0,100); \
		\
		LABEL.h2_diff_q[i] = RegisterObject<TH2I>(Form("%s_h2_diff_q_%u", #LABEL, i), \
			Form("Innovation difference de [q] after layer %u vs. dQ in layer %u", i, i), 400,-2,2, 400,-2,2); \
		LABEL.h2_diff_r[i] = RegisterObject<TH2I>(Form("%s_h2_diff_r_%u", #LABEL, i), \
			Form("Innovation difference dy [mm] vs. dx [mm] after layer %u", i), 500,-2,2, 500,-2,2); \
		LABEL.h2_diff_t[i] = RegisterObject<TH2I>(Form("%s_h2_diff_t_%u", #LABEL, i), \
			Form("Innovation in projected track's matching dx vs. dy [mm] after layer %u", i), 500,-20, 20, 500,-20,20); \
		\
		\
		LABEL.h1_diff_q[i]->GetXaxis()->SetTitle("dq [e]");    LABEL.h1_diff_q[i]->GetYaxis()->SetTitle("count"); \
		LABEL.h1_diff_r[i]->GetXaxis()->SetTitle("|dr| [mm]"); LABEL.h1_diff_r[i]->GetYaxis()->SetTitle("count"); \
		LABEL.h1_diff_t[i]->GetXaxis()->SetTitle("diff [mm]"); LABEL.h1_diff_t[i]->GetYaxis()->SetTitle("count"); \
		\
		LABEL.h2_diff_q[i]->GetXaxis()->SetTitle("Qu - Qv [e]");        LABEL.h2_diff_q[i]->GetYaxis()->SetTitle("Innovation dq [e]"); \
		LABEL.h2_diff_r[i]->GetXaxis()->SetTitle("Innovation dx [mm]"); LABEL.h2_diff_r[i]->GetYaxis()->SetTitle("Innovation dy [mm]"); \
		LABEL.h2_diff_t[i]->GetXaxis()->SetTitle("diff x [mm]");        LABEL.h2_diff_t[i]->GetYaxis()->SetTitle("diff y [mm]");
	
	REGISTER_HISTOS(full_rank)
	REGISTER_HISTOS(half_rank)
	#undef REGISTER_HISTOS
	
	#endif
	}
}

mnd::geom::Line3D RNTrackToLine3D(const RNFOOTTrack& t) noexcept {
	return *t;
}

/* Instantiate the massive template. */
template mnd::geom::VertexingResult<RNFOOTTrack>
mnd::geom::FindVertexingTracksMut(std::vector<RNFOOTTrack> &, double );

ClassImp(FOOTQ);
ClassImp(FOOTHit);
ClassImp(RNFOOTPair);
ClassImp(RNFOOTTrack);
ClassImp(RNFOOTHit);
ClassImp(RNFOOTHit::Vertex);

ClassImp(SFOOTLayerGeometry);
ClassImp(STrackingGeometry);
ClassImp(SCovarianceMatrix);
ClassImp(SCovarianceMatrixSequence);
ClassImp(FOOTQCov);
