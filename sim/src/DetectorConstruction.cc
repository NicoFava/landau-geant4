#include "DetectorConstruction.hh"
#include "DetectorMessenger.hh"

#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ProductionCuts.hh"
#include "G4Region.hh"
#include "G4RegionStore.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"

#include <string>

DetectorConstruction::DetectorConstruction()
    : fMessenger(std::make_unique<DetectorMessenger>(this)) {}

DetectorConstruction::~DetectorConstruction() = default;

void DetectorConstruction::SetPlaneThickness(G4double thickness) {
    fConfig.planeThickness = thickness;
}

void DetectorConstruction::SetPlaneSizeXY(G4double sizeXY) {
    fConfig.planeSizeXY = sizeXY;
}

void DetectorConstruction::SetPlaneSpacingZ(G4double spacingZ) {
    fConfig.planeSpacingZ = spacingZ;
}

G4VPhysicalVolume* DetectorConstruction::Construct() {
    auto* nist = G4NistManager::Instance();
    auto* airMat = nist->FindOrBuildMaterial("G4_AIR");
    auto* siMat  = nist->FindOrBuildMaterial("G4_Si");

    constexpr G4bool kCheckOverlaps = true;

    // World volume (G4_AIR)
    auto* worldSolid = new G4Box("World",
                                 0.5 * fConfig.worldSizeXY,
                                 0.5 * fConfig.worldSizeXY,
                                 0.5 * fConfig.worldSizeZ);
    auto* worldLogic = new G4LogicalVolume(worldSolid, airMat, "World");
    auto* worldPhys  = new G4PVPlacement(nullptr,
                                         G4ThreeVector{},
                                         worldLogic,
                                         "World",
                                         nullptr,
                                         false,
                                         0,
                                         kCheckOverlaps);

    // Silicon detector plane logical volume (shared across the 3 parallel planes)
    auto* siSolid = new G4Box("SiPlane",
                              0.5 * fConfig.planeSizeXY,
                              0.5 * fConfig.planeSizeXY,
                              0.5 * fConfig.planeThickness);
    fSiLogic = new G4LogicalVolume(siSolid, siMat, "SiPlane");

    for (G4int i = 0; i < LandauSim::DetectorConfig::kNumPlanes; ++i) {
        const G4double zPos = fConfig.firstPlaneZ + i * fConfig.planeSpacingZ;
        const std::string name = "SiPlane_" + std::to_string(i + 1);
        new G4PVPlacement(nullptr,
                          G4ThreeVector(0.0, 0.0, zPos),
                          fSiLogic,
                          name,
                          worldLogic,
                          false,
                          i,
                          kCheckOverlaps);
    }

    // Dedicated G4Region for Silicon planes with low production cut (10 um default)
    auto* siRegion = G4RegionStore::GetInstance()->GetRegion("SiPlanesRegion", false);
    if (!siRegion) {
        siRegion = new G4Region("SiPlanesRegion");
    }
    siRegion->AddRootLogicalVolume(fSiLogic);

    auto* cuts = new G4ProductionCuts();
    cuts->SetProductionCut(fConfig.siRegionCut, "gamma");
    cuts->SetProductionCut(fConfig.siRegionCut, "e-");
    cuts->SetProductionCut(fConfig.siRegionCut, "e+");
    cuts->SetProductionCut(fConfig.siRegionCut, "proton");
    siRegion->SetProductionCuts(cuts);

    return worldPhys;
}
