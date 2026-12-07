#include "Telescope.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4Transform3D.hh"
#include <cmath>

void transport::place_telescope(
	const Config& config,
	G4LogicalVolume* world_lv,
	std::optional<double> half_width,
	double origin_z,
	bool use_vacuum
) {
	// Use the material database for the configured layers and for the vacuum-only validation run.
	auto* nist = G4NistManager::Instance();
	auto* vacuum = nist->FindOrBuildMaterial("G4_Galactic");
	double before_si = 0;
	for(const auto& layer: config.materials) {
		if(layer.name == "G4_Si") {
			before_si += layer.thickness_mm / 2;
			break;
		}
		before_si += layer.thickness_mm;
	}
	for(size_t i=0; i<N; ++i) {
		const auto& plane = config.planes[i];
		
		// Rotate each slab about the beam axis so its local measuring axis follows the detector alignment.
		G4RotationMatrix rotation;
		rotation.rotateZ(atan2(plane.b, plane.a) - (plane.u ? 0. : 90*deg));
		double cursor = plane.z_mm - before_si;
		
		for(const auto& layer: config.materials) {
			auto* material = use_vacuum ? vacuum : nist->FindOrBuildMaterial(layer.name);
			if(!material) throw std::runtime_error("Unknown Geant4 material: " + layer.name);
			const bool silicon = layer.name == "G4_Si";
			
			// Split silicon into two volumes so crossing the midplane creates a Geant4 step boundary.
			const int pieces = silicon ? 2 : 1;
			for(int part=0; part<pieces; ++part) {
				const double t = layer.thickness_mm/pieces;
				const std::string name = silicon ? (part ? "SiliconDown" : "SiliconUp") : "Passive";
				const double half_x = half_width.value_or(layer.width_x_mm/2) * mm;
				const double half_y = half_width.value_or(layer.width_y_mm/2) * mm;
				
				// Define a material-filled box with half-lengths in Geant4 units.
				auto* lv = new G4LogicalVolume(new G4Box(name, half_x, half_y, t*mm/2), material, name);
				const G4ThreeVector position{plane.a*plane.offset_mm*mm, plane.b*plane.offset_mm*mm,
					(cursor+t/2-origin_z)*mm};
				
				// Place the rotated slab in the world with the detector index as its copy number and check overlaps.
				new G4PVPlacement(G4Transform3D(rotation, position), lv, name, world_lv, false,
					static_cast<int>(i), true);
				cursor += t;
			}
		}
	}
}
