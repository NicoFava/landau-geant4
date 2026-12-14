#include "PhysicsList.hh"

#include "G4DecayPhysics.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4HadronicParameters.hh"
#include "G4ProductionCutsTable.hh"
#include "G4RadioactiveDecayPhysics.hh"
#include "G4SystemOfUnits.hh"

PhysicsList::PhysicsList(const LandauSim::DetectorConfig& config)
    : G4VModularPhysicsList(),
      fDefaultCut(config.defaultCut),
      fMinProdEnergy(config.minProdEnergy) {
    SetVerboseLevel(1);

    // Ensure long-lived isotopes such as 90Sr (T1/2 = 28.8 y) decay in Geant4 11+
    G4HadronicParameters::Instance()->SetTimeThresholdForRadioactiveDecay(1.0e+60 * CLHEP::year);

    RegisterPhysics(new G4EmStandardPhysics_option4(verboseLevel));
    RegisterPhysics(new G4DecayPhysics(verboseLevel));
    RegisterPhysics(new G4RadioactiveDecayPhysics(verboseLevel));
}

void PhysicsList::SetCuts() {
    G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(fMinProdEnergy, 100.0 * GeV);
    SetDefaultCutValue(fDefaultCut);
    SetCutsWithDefault();

    if (verboseLevel > 0) {
        DumpCutValuesTable();
    }
}
