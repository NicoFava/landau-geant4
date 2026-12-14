#ifndef DETECTOR_MESSENGER_HH
#define DETECTOR_MESSENGER_HH

#include "G4UImessenger.hh"
#include "globals.hh"

#include <memory>

class DetectorConstruction;
class G4UIdirectory;
class G4UIcmdWithADoubleAndUnit;

class DetectorMessenger : public G4UImessenger {
public:
    explicit DetectorMessenger(DetectorConstruction* detector);
    ~DetectorMessenger() override;

    void SetNewValue(G4UIcommand* command, G4String newValue) override;

private:
    DetectorConstruction* fDetector = nullptr;
    std::unique_ptr<G4UIdirectory> fDetDir;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fThicknessCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fSizeXYCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fSpacingCmd;
};

#endif // DETECTOR_MESSENGER_HH
