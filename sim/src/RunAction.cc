#include "RunAction.hh"

#include "G4AnalysisManager.hh"
#include "G4Run.hh"

#include <string>

namespace {
bool EndsWith(const std::string& str, const std::string& suffix) {
    return str.size() >= suffix.size() &&
           str.compare(str.size() - suffix.size(), suffix.size(), suffix) == 0;
}
} // namespace

RunAction::RunAction() {
    auto* analysisManager = G4AnalysisManager::Instance();
    analysisManager->SetDefaultFileType("csv");
    analysisManager->SetVerboseLevel(1);
    analysisManager->SetFileName("output/landau_output.csv");

    analysisManager->CreateNtuple("edep", "Silicon Planes Energy Deposition");
    analysisManager->CreateNtupleIColumn("event_id");
    analysisManager->CreateNtupleDColumn("edep_p1_keV");
    analysisManager->CreateNtupleDColumn("edep_p2_keV");
    analysisManager->CreateNtupleDColumn("edep_p3_keV");
    analysisManager->FinishNtuple();
}

void RunAction::BeginOfRunAction(const G4Run*) {
    auto* analysisManager = G4AnalysisManager::Instance();
    const std::string fileName = analysisManager->GetFileName();

    // Geant4 MT ntuple merging is supported for ROOT, not CSV
    analysisManager->SetNtupleMerging(EndsWith(fileName, ".root"));
    analysisManager->OpenFile();
}

void RunAction::EndOfRunAction(const G4Run*) {
    auto* analysisManager = G4AnalysisManager::Instance();
    analysisManager->Write();
    analysisManager->CloseFile();
}
