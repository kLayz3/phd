#pragma once

#include "TransportConfig.hh"
#include <optional>

class G4LogicalVolume;

namespace transport {

void place_telescope(
	const Config& ,         // cfg
	G4LogicalVolume* ,      // world
	std::optional<double> , // half_width
	double ,                // origin_z
	bool                    // use_vacuum
);

} // namespace transport
