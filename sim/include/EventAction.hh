#ifndef EVENT_ACTION_HH
#define EVENT_ACTION_HH

#include "DetectorConfig.hh"
#include "G4UserEventAction.hh"
#include "globals.hh"

#include <array>

class G4Event;

class EventAction : public G4UserEventAction {
public:
    EventAction() = default;
    ~EventAction() override = default;

    void BeginOfEventAction(const G4Event* event) override;
    void EndOfEventAction(const G4Event* event) override;

    void AddEdep(G4int planeIdx, G4double edep);

private:
    std::array<G4double, LandauSim::DetectorConfig::kNumPlanes> fEdep{};
};

#endif // EVENT_ACTION_HH
