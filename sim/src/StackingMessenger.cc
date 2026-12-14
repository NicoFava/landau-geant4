#include "StackingMessenger.hh"

#include "G4SystemOfUnits.hh"
#include "G4UIcmdWithABool.hh"
#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIdirectory.hh"

#include <cmath>

StackingMessenger::StackingMessenger(LandauSim::StackingConfig& config)
    : fConfig(config) {
    fSimDir = std::make_unique<G4UIdirectory>("/sim/");
    fSimDir->SetGuidance("Simulation runtime controls (decay chain handling and cone filter).");

    fKillY90Cmd = std::make_unique<G4UIcmdWithABool>("/sim/killDaughterY90", this);
    fKillY90Cmd->SetGuidance("Kill secondary 90Y ion produced by 90Sr decay to avoid same-event pileup.");
    fKillY90Cmd->SetParameterName("KillY90", false);
    fKillY90Cmd->AvailableForStates(G4State_PreInit, G4State_Idle);

    fConeAngleCmd = std::make_unique<G4UIcmdWithADoubleAndUnit>("/sim/setDecayConeAngle", this);
    fConeAngleCmd->SetGuidance("Max polar angle around +z for RadioactiveDecay e-/e+/gamma products (180 deg = full 4pi).");
    fConeAngleCmd->SetParameterName("HalfAngle", false);
    fConeAngleCmd->SetRange("HalfAngle > 0. && HalfAngle <= 180.");
    fConeAngleCmd->SetUnitCategory("Angle");
    fConeAngleCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
}

StackingMessenger::~StackingMessenger() = default;

void StackingMessenger::SetNewValue(G4UIcommand* command, G4String newValue) {
    if (command == fKillY90Cmd.get()) {
        fConfig.killDaughterY90 = fKillY90Cmd->GetNewBoolValue(newValue);
    } else if (command == fConeAngleCmd.get()) {
        const G4double angleRad = fConeAngleCmd->GetNewDoubleValue(newValue);
        if (angleRad >= 179.999 * deg) {
            fConfig.decayConeCosMin = -1.0;
        } else {
            fConfig.decayConeCosMin = std::cos(angleRad);
        }
    }
}
