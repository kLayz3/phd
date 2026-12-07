#include "monad/accessories/formatting.hxx"
#include "monad/accessories/meta.hxx"

#include "TransportConfig.hh"
#include "util/JSONParser.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>

namespace transport {

Config load_config(const std::string& setup_path, const std::string& ion) {
	const auto setup = ParseJSON(setup_path);
	Config result {};
	
	result.provenance = {
		{"sources",
			{
				{"setup", std::filesystem::absolute(setup_path).lexically_normal().string()}
			}
		},
		{"ion", ion},
		{"units",
			{
				{"position", "mm"}, {"slopes", "dimensionless"}, {"energy", "MeV"}
			}
		},
		{"measurement", "primary crossing at silicon midplane; bare detector-axis coordinate"}
	};
	u32 silicon = 0;
	
	for(const auto& item: setup.at("DSSSD").at("composition")) {
		auto name = item.at("material").get<std::string>();
		if(name == "Si") name = "G4_Si";
		
		const f64 thickness = item.at("thickness").get<f64>() * 1000;
		const f64 width_x = item.value("width_x", 96.0);
		const f64 width_y = item.value("width_y", 96.0);
		
		if(!mnd::is_positive(thickness, width_x, width_y))
			ERROR("Material thickness and transverse dimensions must be finite and positive.");
		if(name == "G4_Si") {
			++silicon;
			result.effective_pitch_mm = item.value("effective pitch", 150.0) * 0.001;
			if(!mnd::is_positive(result.effective_pitch_mm))
				ERROR("The effective strip pitch must be finite and positive.");
		}

		result.materials.push_back({name, thickness, width_x, width_y});
		result.provenance["composition_per_detector"].push_back({
			{"material", name}, {"thickness_mm", thickness}, {"width_x_mm", width_x}, {"width_y_mm", width_y}
		});
	}
	if(silicon != 1) ERROR("Composition must contain exactly one Si/G4_Si measurement slab");
	result.provenance["effective_pitch_mm"] = result.effective_pitch_mm;
	
	const auto& box = setup.at("box");
	const auto positions = box.at("det_pos").get<std::vector<f64>>();
	if(positions.size() != N)
		ERROR("Expected {} detector positions, received: {}", N, positions.size());
	
	std::array<bool, N> seen{};
	std::array<std::array<bool, 2>, N/2> axes{};

	for(const auto& item: setup.items()) {
		if(item.key().compare(0, 4, "FOOT") != 0) continue;
		
		const auto& detector = item.value();
		const u32 index = detector.at("N").get<u32>();

		if(index >= N || seen[index]) ERROR("Invalid or duplicate FOOT index");
		seen[index] = true;
		
		const auto orientation = detector.at("orientation").get<std::string>();
		const auto axis = orientation.empty() ? ' ' : orientation.back();
		
		if(axis != 'x' && axis != 'y')
			MND_THROW("Unknown detector orientation. Got '{}' but expected 'x' or 'y'", axis);

		const bool u = (axis == 'x');
		if(axes[index/2][u])
			ERROR("Pair has duplicate readout axes");
		
		axes[index/2][u] = true;
		
		const f64 angle = detector.at("delta_a").get<f64>() * M_PI/180;
		const f64 z = positions[index] + detector.value("dz", 0.0) - box.at("target").at("dz").get<f64>();
		const f64 offset = detector.at("delta_p").get<f64>();

		if(!mnd::isfinite(z, angle, offset))
			ERROR("Detector geometry (z,angle,offset) must be finite");

		result.planes[index] = { item.key(), index/2, u, z,
			u ? std::cos(angle) : -std::sin(angle),
			u ? std::sin(angle) :  std::cos(angle), offset
		};
	}
	if( !std::all_of(seen.begin(), seen.end(), [](bool value) { return value; }) )
		ERROR("Missing FOOT geometry? Array is: {}", seen);
	
	for(size_t i=1; i<N; ++i)
		if(result.planes[i].z_mm <= result.planes[i-1].z_mm)
			ERROR("Detector indices must be in increasing z order");

	for(size_t i=0; i<N; ++i) {
		const auto& p = result.planes[i];
		result.provenance["planes"].push_back({
			{"index", i}, {"name", p.name}, {"pair", p.pair},
			{"axis", p.u ? "u" : "v"}, {"z_mm", p.z_mm}, {"a", p.a}, {"b", p.b}, {"offset_mm", p.offset_mm}
		});
	}
	return result;
}

} // namespace transport
