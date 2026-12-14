#ifndef PHYSICS_LIST_HH
#define PHYSICS_LIST_HH

#include "DetectorConfig.hh"
#include "G4VModularPhysicsList.hh"
#include "globals.hh"

class PhysicsList : public G4VModularPhysicsList {
public:
    explicit PhysicsList(const LandauSim::DetectorConfig& config);
    ~PhysicsList() override = default;

    void SetCuts() override;

private:
    G4double fDefaultCut;
    G4double fMinProdEnergy;
};

#endif // PHYSICS_LIST_HH
