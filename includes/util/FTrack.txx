#pragma once

namespace mnd::track::detail {

/* Stack (u,v) rows in layer order. Keep their original indices for taking the
 * same submatrix from the full measurement covariance matrix.. */
template<size_t N, size_t K, typename F>
void for_each_design(const std::array<FLayerInfo, N>& layers, F&& visit) {
	using Types = IndexLookupTable<N,K>;
	for(size_t index = 0; index < Types::n_combinations; ++index) {
		typename Types::Matrix design {};
		typename Types::OffsetVector offset {};

		const u32 mask = mnd::combi::combo_lookup_table<N,K>[index];
		
		auto rows = mnd::make_filled_array<size_t, 2*K>(0); // to be explicit.
		Eigen::Index row = 0;
		for(size_t i = 0; i < N; ++i) {
			if(mask & (1U << i)) {
				design.template middleRows<2>(row) = layers[i].A;
				offset.template middleRows<2>(row) = layers[i].dxy;
				rows[row] = 2*i;
				rows[row+1] = 2*i+1;
				row += 2;
			}
		}
		visit(index, mask, design, offset, rows);
	}
}
} // namespace mnd::track::detail

template<size_t N, size_t K>
void DesignMatrix<N,K>::init(const std::array<FLayerInfo, N>& layers) {
	mnd::track::detail::for_each_design<N,K>(layers,
		[&](size_t index, u32 mask, const auto& design, const auto& offset, const auto& ) {
			auto& [qr, stored_offset] = table[index];
			qr.compute(design);
			if(qr.rank() != 4)
				ERROR("Rank-deficient tracking geometry for mask {:#x}.", mask);
			stored_offset = offset;
		});
}

template<size_t N, size_t K>
void DesignMatrixCov<N,K>::init(const std::array<FLayerInfo, N>& layers,
                                const CovarianceMatrixSequence<N>& covariances)
{
	mnd::track::detail::for_each_design<N,K>(layers,
		[&](size_t index, u32 mask, const auto& design, const auto& offset, const auto& rows) {
			QRLSequence by_charge; // initially empty
			
			for(const auto& [interval, full] : covariances) {
				LowerCholeskyInverse covariance;
				for(size_t i = 0; i < rows.size(); ++i)
					for(size_t j = 0; j < rows.size(); ++j)
						covariance(i,j) = full(rows[i], rows[j]);

				if(!covariance.allFinite() || !covariance.isApprox(covariance.transpose()))
					ERROR("Nonfinite or asymmetric covariance for charge {}, mask {:#x}.", interval, mask);
				const auto chol = covariance.llt();
				if(chol.info() != Eigen::Success)
					ERROR("Covariance is not positive definite for charge {}, mask {:#x}.", interval, mask);

				// C = L Lᵀ. Multiply the design here and the measurement RHS at fit time.
				LowerCholeskyInverse whitening // L⁻¹
					= chol.matrixL().solve(LowerCholeskyInverse::Identity());
				typename Base::QR qr(whitening * design);

				if(qr.rank() != 4)
					ERROR("Rank-deficient weighted fit for charge {}, mask {:#x}.", interval, mask);
				by_charge.push_back(interval, std::make_pair(std::move(qr), std::move(whitening)));
			}
			table[index] = { std::move(by_charge), offset };
		});
}

template<size_t N>
void TrackingGeometry<N>::init(const CovarianceMatrixSequence<N>& covariances) {
	mnd::static_for<2, N+1>([&](auto k) {
		constexpr size_t K = decltype(k)::value;

		this->fit.template get<K>()
			.init(this->layer);
		this->cov_enabled_fit.template get<K>()
			.init(this->layer, covariances);
	});
}
