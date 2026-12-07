#pragma once

#include "monad/accessories/primitives.hxx"
#include "nlohmann/json.hpp"
#include <array>
#include <string>
#include <vector>

namespace transport {

inline constexpr size_t N = 8;

struct MaterialLayer {
	std::string name;
	f64 thickness_mm, width_x_mm, width_y_mm;
};
struct Plane {
	std::string name;
	u32 pair;
	bool u; // true => x-measuring ; false => y-measuring
	f64 z_mm, a, b, offset_mm;
	// The FOOT measurement is:
	// a*x + b*y - offset_mm , where (x,y) is the world coordinates, (in mm)
};
struct Config {
	std::array<Plane, N> planes;
	std::vector<MaterialLayer> materials;
	f64 effective_pitch_mm;
	nlohmann::json provenance;
};

Config load_config(const std::string& setup, const std::string& ion);

} // namespace transport
