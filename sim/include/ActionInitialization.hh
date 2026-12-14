#ifndef ACTION_INITIALIZATION_HH
#define ACTION_INITIALIZATION_HH

#include "StackingAction.hh"
#include "G4VUserActionInitialization.hh"

#include <memory>

class DetectorConstruction;
class StackingMessenger;

class ActionInitialization : public G4VUserActionInitialization {
public:
    explicit ActionInitialization(const DetectorConstruction* detector);
    ~ActionInitialization() override;

    void BuildForMaster() const override;
    void Build() const override;

private:
    const DetectorConstruction* fDetector = nullptr;
    LandauSim::StackingConfig fStackingConfig;
    std::unique_ptr<StackingMessenger> fStackingMessenger;
};

#endif // ACTION_INITIALIZATION_HH
