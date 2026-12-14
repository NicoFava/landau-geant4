#ifndef DETECTOR_CONSTRUCTION_HH
#define DETECTOR_CONSTRUCTION_HH

#include "DetectorConfig.hh"
#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

#include <memory>

class G4LogicalVolume;
class G4VPhysicalVolume;
class DetectorMessenger;

class DetectorConstruction : public G4VUserDetectorConstruction {
public:
    DetectorConstruction();
    ~DetectorConstruction() override;

    G4VPhysicalVolume* Construct() override;

    const G4LogicalVolume* GetSiLogicalVolume() const { return fSiLogic; }
    const LandauSim::DetectorConfig& GetConfig() const { return fConfig; }

    void SetPlaneThickness(G4double thickness);
    void SetPlaneSizeXY(G4double sizeXY);
    void SetPlaneSpacingZ(G4double spacingZ);

private:
    LandauSim::DetectorConfig fConfig;
    G4LogicalVolume* fSiLogic = nullptr;
    std::unique_ptr<DetectorMessenger> fMessenger;
};

#endif // DETECTOR_CONSTRUCTION_HH
