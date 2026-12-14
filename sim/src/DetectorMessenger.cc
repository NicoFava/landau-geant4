#include "DetectorMessenger.hh"
#include "DetectorConstruction.hh"

#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIdirectory.hh"

DetectorMessenger::DetectorMessenger(DetectorConstruction* detector)
    : fDetector(detector) {
    fDetDir = std::make_unique<G4UIdirectory>("/det/");
    fDetDir->SetGuidance("Geometry configuration for Silicon Landau telescope.");

    fThicknessCmd = std::make_unique<G4UIcmdWithADoubleAndUnit>("/det/setThickness", this);
    fThicknessCmd->SetGuidance("Set thickness of each Silicon plane (before /run/initialize).");
    fThicknessCmd->SetParameterName("Thickness", false);
    fThicknessCmd->SetRange("Thickness > 0.");
    fThicknessCmd->SetUnitCategory("Length");
    fThicknessCmd->AvailableForStates(G4State_PreInit);

    fSizeXYCmd = std::make_unique<G4UIcmdWithADoubleAndUnit>("/det/setSizeXY", this);
    fSizeXYCmd->SetGuidance("Set active transverse size (X = Y) of Silicon planes.");
    fSizeXYCmd->SetParameterName("SizeXY", false);
    fSizeXYCmd->SetRange("SizeXY > 0.");
    fSizeXYCmd->SetUnitCategory("Length");
    fSizeXYCmd->AvailableForStates(G4State_PreInit);

    fSpacingCmd = std::make_unique<G4UIcmdWithADoubleAndUnit>("/det/setSpacing", this);
    fSpacingCmd->SetGuidance("Set center-to-center spacing along +z between Silicon planes.");
    fSpacingCmd->SetParameterName("SpacingZ", false);
    fSpacingCmd->SetRange("SpacingZ > 0.");
    fSpacingCmd->SetUnitCategory("Length");
    fSpacingCmd->AvailableForStates(G4State_PreInit);
}

DetectorMessenger::~DetectorMessenger() = default;

void DetectorMessenger::SetNewValue(G4UIcommand* command, G4String newValue) {
    if (command == fThicknessCmd.get()) {
        fDetector->SetPlaneThickness(fThicknessCmd->GetNewDoubleValue(newValue));
    } else if (command == fSizeXYCmd.get()) {
        fDetector->SetPlaneSizeXY(fSizeXYCmd->GetNewDoubleValue(newValue));
    } else if (command == fSpacingCmd.get()) {
        fDetector->SetPlaneSpacingZ(fSpacingCmd->GetNewDoubleValue(newValue));
    }
}
