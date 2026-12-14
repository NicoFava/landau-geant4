#include "EventAction.hh"

#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4SystemOfUnits.hh"

void EventAction::BeginOfEventAction(const G4Event*) {
    fEdep.fill(0.0);
}

void EventAction::AddEdep(G4int planeIdx, G4double edep) {
    if (planeIdx >= 0 && planeIdx < LandauSim::DetectorConfig::kNumPlanes) {
        fEdep[static_cast<std::size_t>(planeIdx)] += edep;
    }
}

void EventAction::EndOfEventAction(const G4Event* event) {
    if (fEdep[0] <= 0.0 && fEdep[1] <= 0.0 && fEdep[2] <= 0.0) {
        return;
    }

    auto* analysisManager = G4AnalysisManager::Instance();
    analysisManager->FillNtupleIColumn(0, event->GetEventID());
    analysisManager->FillNtupleDColumn(1, fEdep[0] / keV);
    analysisManager->FillNtupleDColumn(2, fEdep[1] / keV);
    analysisManager->FillNtupleDColumn(3, fEdep[2] / keV);
    analysisManager->AddNtupleRow();
}
