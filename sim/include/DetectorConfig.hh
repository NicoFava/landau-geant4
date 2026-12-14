#ifndef DETECTOR_CONFIG_HH
#define DETECTOR_CONFIG_HH

#include "G4SystemOfUnits.hh"
#include "globals.hh"

namespace LandauSim {

struct DetectorConfig {
    // World volume dimensions (filled with G4_AIR)
    G4double worldSizeXY = 20.0 * cm;
    G4double worldSizeZ  = 30.0 * cm;

    // 3 parallel Silicon (G4_Si) detector planes along +z
    static constexpr G4int kNumPlanes = 3;
    G4double planeThickness = 200.0 * um;
    G4double planeSizeXY    = 20.0 * mm; // 2 cm x 2 cm active area
    G4double planeSpacingZ  = 0.6 * mm;  // center-to-center pitch (0.4 mm air gap + 0.2 mm Si)
    G4double firstPlaneZ    = 0.0 * mm;  // P1 at z=0, P2 at z=+0.6 mm, P3 at z=+1.2 mm

    // Production cuts
    G4double defaultCut     = 0.7 * mm;  // world (air)
    G4double siRegionCut    = 10.0 * um; // SiPlanesRegion (delta rays / Landau-Vavilov)
    G4double minProdEnergy  = 250.0 * eV;
};

} // namespace LandauSim

#endif // DETECTOR_CONFIG_HH
