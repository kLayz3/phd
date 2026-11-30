#include "util/FTrack.h"

FLayerInfo::Prediction FLayerInfo::prediction(const FTrack& ft) const noexcept {
	const auto nl = ft.l.normal();
	static_assert(mnd::size<decltype(nl)>() == 4, "Normal representation must be statically sized with 4 elements.");

	Eigen::Map<const Eigen::Vector4d> mapv = Eigen::Map<const Eigen::Vector4d>{ nl.data() };

	return {
		.p = A*mapv - dxy,
		.q = ft.q.mean()
	};
}


