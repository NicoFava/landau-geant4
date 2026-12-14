#ifndef STACKING_ACTION_HH
#define STACKING_ACTION_HH

#include "G4UserStackingAction.hh"
#include "globals.hh"

namespace LandauSim {
struct StackingConfig {
    G4bool killDaughterY90 = false;
    G4double decayConeCosMin = -1.0; // cos(180 deg): full 4pi (disabled)
};
} // namespace LandauSim

class StackingAction : public G4UserStackingAction {
public:
    explicit StackingAction(const LandauSim::StackingConfig& config);
    ~StackingAction() override = default;

    G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track* track) override;

private:
    const LandauSim::StackingConfig& fConfig;
};

#endif // STACKING_ACTION_HH
