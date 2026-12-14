#include "ActionInitialization.hh"
#include "DetectorConfig.hh"
#include "DetectorConstruction.hh"
#include "PhysicsList.hh"

#include "G4RunManagerFactory.hh"
#include "G4UImanager.hh"
#include "G4Version.hh"

#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>

namespace {
void PrintUsage(const char* progName) {
    std::cout << "Usage: " << progName << " <macro.mac> [nThreads]\n"
              << "  Geant4 version: " << G4Version << "\n"
              << "  Batch-mode Silicon Landau telescope simulation.\n"
              << "  Default telescope: " << LandauSim::DetectorConfig::kNumPlanes
              << " Si planes, thickness = "
              << LandauSim::DetectorConfig{}.planeThickness / um << " um.\n";
}
} // namespace

int main(int argc, char** argv) {
    if (argc < 2 || std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h") {
        PrintUsage(argv[0]);
        return (argc >= 2) ? 0 : 1;
    }

    const std::string macroFile = argv[1];
    G4int nThreads = 0;
    if (argc >= 3) {
        nThreads = std::atoi(argv[2]);
    }

    auto runManager = std::unique_ptr<G4RunManager>(
        G4RunManagerFactory::CreateRunManager(G4RunManagerType::Default));

    if (nThreads > 0) {
        runManager->SetNumberOfThreads(nThreads);
    }

    auto* detector = new DetectorConstruction();
    runManager->SetUserInitialization(detector);
    runManager->SetUserInitialization(new PhysicsList(detector->GetConfig()));
    runManager->SetUserInitialization(new ActionInitialization(detector));

    auto* uiManager = G4UImanager::GetUIpointer();
    const G4int status = uiManager->ApplyCommand("/control/execute " + macroFile);
    return (status == 0) ? 0 : 1;
}
