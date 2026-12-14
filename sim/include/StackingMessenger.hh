#ifndef STACKING_MESSENGER_HH
#define STACKING_MESSENGER_HH

#include "StackingAction.hh"
#include "G4UImessenger.hh"
#include "globals.hh"

#include <memory>

class G4UIdirectory;
class G4UIcmdWithABool;
class G4UIcmdWithADoubleAndUnit;

class StackingMessenger : public G4UImessenger {
public:
    explicit StackingMessenger(LandauSim::StackingConfig& config);
    ~StackingMessenger() override;

    void SetNewValue(G4UIcommand* command, G4String newValue) override;

private:
    LandauSim::StackingConfig& fConfig;
    std::unique_ptr<G4UIdirectory> fSimDir;
    std::unique_ptr<G4UIcmdWithABool> fKillY90Cmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fConeAngleCmd;
};

#endif // STACKING_MESSENGER_HH
