#include "TFOOTHitCont.h"

#include "monad/monad.hxx"
#include "util/FTrack.h"
#include "util/JSONParser.h"
#include "util/Geometry.h"
#include "util/FloatHacks.hxx"
#include "util/TextUtils.h"
#include "util/EigenFormatting.hxx"

#include "TParameter.h"
#include "util/json_struct_def.hh"
#include <algorithm>
#include <memory>

using json = nlohmann::json;

static nlohmann::json setup {};
static std::array<FOOTQCov, RNFOOTHit::N_PAIRS> cov_setup;
static FOOTBoxParam _box {};

// Used by TFOOTHitProc after TFOOTHitCont::Init() has loaded the config.
CovarianceMatrixSequence<RNFOOTHit::N_PAIRS> g_foot_covariances;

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

std::unique_ptr<TrackingGeometry<NP>>
tg_from_stg(const STrackingGeometry& stg) {
	auto result = std::make_unique<TrackingGeometry<NP>>();

	for(u32 i = 0; i < NP; ++i) {
		const auto& saved = stg.layer[i];
		auto& layer = result->layer[i];
		for(Eigen::Index row = 0; row < 2; ++row) {
			for(Eigen::Index col = 0; col < 4; ++col)
				layer.A(row, col) = saved.A[4 * row + col];
			layer.dxy(row) = saved.dxy[row];
			layer.z(row) = saved.z[row];
		}
	}

	result->init();
	return result;
}

namespace {

using FT = typename FLayerInfo::EntryXYUnderlyingType;
constexpr int N_MEASUREMENTS = static_cast<int>(2 * NP);
using Cov = CovarianceMatrix<FT, N_MEASUREMENTS>;

Cov cov_from_scov_single(const TMatrixDSym& scov) {
	if(!scov.IsValid() || scov.GetNrows() != N_MEASUREMENTS || scov.GetNcols() != N_MEASUREMENTS)
		ERROR("Expected a valid {}x{} FOOT covariance, got {}x{}.",
			N_MEASUREMENTS, N_MEASUREMENTS, scov.GetNrows(), scov.GetNcols());

	using RootMatrix = CovarianceMatrix<double, N_MEASUREMENTS, Eigen::RowMajor>;
	return Eigen::Map<const RootMatrix>(scov.GetMatrixArray()).cast<FT>();
}

} // namespace

std::unique_ptr<CovarianceMatrixSequence<NP>>
cov_from_scov(const SCovarianceMatrixSequence& scm) {
	auto result = std::make_unique<CovarianceMatrixSequence<NP>>();
	for(const auto& item : scm) {
		result->push_back(
			mnd::Interval{item.interval},
			cov_from_scov_single(item.covariance)
		);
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

	CovarianceMatrixSequence<N_PAIRS> parsed_covariances;
	constexpr const char* cv_key = "Covariance Setup";

	if(it = info.find(cv_key); it != info.end()) {
		auto j = ParseJSON(it->second);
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
		if(jit != j.end()) {
			if(!jit->is_object())
				ERROR("Expected a covariance object in '{}'.", it->second);

			constexpr size_t n = 2 * N_PAIRS;
			using Rows = std::array<std::array<f64, n>, n>;

			for(const auto& [k,v] : jit->items()) {
				const auto& values = v.at("value");
				if(!values.is_array() || values.size() != n ||
					!std::all_of(values.begin(), values.end(), [](const auto& row) {
						return row.is_array() && row.size() == n;
					}))
					ERROR("Expected a {}x{} covariance for charge interval '{}' in '{}'.",
						n, n, k, it->second);

				const auto rows = values.get<Rows>();
				auto& matrix = parsed_covariances.emplace_back(mnd::Interval<f64>::from(k)).second;
				for(size_t i = 0; i < n; ++i)
					for(size_t j = 0; j < n; ++j)
						matrix(i,j) = rows[i][j];

				if(!matrix.allFinite() || matrix != matrix.transpose())
					ERROR("Expected a finite, symmetric covariance for charge interval '{}' in '{}'.",
						k, it->second);
			}

			WARN("Covariances passed in. They are:\n{:n: .6e}\n", parsed_covariances);
		}
	} else {
		WARN("'{}' key not found for info ({}) passed to TFOOTHitCont::Init(). Not a problem. "
			"Will just use all the defaulted values: {}\n", cv_key,
			mnd::type_name<TDictInfo>(), cov_setup.back());
	}
	g_foot_covariances = std::move(parsed_covariances);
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
	scov = RegisterObject<SCovarianceMatrixSequence>("covariance", mnd::noop_fn<SCovarianceMatrixSequence>(), SCovarianceMatrixSequence{});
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
ClassImp(FOOTQCov);
