#include "SteppingAction.hh"
#include "DetectorConstruction.hh"
#include "EventAction.hh"

#include "G4LogicalVolume.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4VPhysicalVolume.hh"

SteppingAction::SteppingAction(const DetectorConstruction* detector, EventAction* eventAction)
    : fDetector(detector),
      fEventAction(eventAction) {}

void SteppingAction::UserSteppingAction(const G4Step* step) {
    const G4double edep = step->GetTotalEnergyDeposit();
    if (edep <= 0.0) {
        return;
    }

    if (!fSiVolume) {
        fSiVolume = fDetector->GetSiLogicalVolume();
    }

    const auto* prePoint = step->GetPreStepPoint();
    const auto* touchable = prePoint->GetTouchable();
    const auto* physVol = touchable->GetVolume();
    if (physVol != nullptr && physVol->GetLogicalVolume() == fSiVolume) {
        fEventAction->AddEdep(touchable->GetCopyNumber(), edep);
    }
}
