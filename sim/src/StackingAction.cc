#include "StackingAction.hh"

#include "G4ParticleDefinition.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"

#include <string>

StackingAction::StackingAction(const LandauSim::StackingConfig& config)
    : fConfig(config) {}

G4ClassificationOfNewTrack StackingAction::ClassifyNewTrack(const G4Track* track) {
    if (track->GetParentID() == 0) {
        return fUrgent;
    }

    const auto* particle = track->GetParticleDefinition();

    // Prevent artificial pileup between 90Sr (T1/2 = 28.8 y) and daughter 90Y (T1/2 = 64 h)
    // within a single Geant4 event when simulating secular equilibrium via GPS.
    if (fConfig.killDaughterY90 &&
        particle->GetAtomicNumber() == 39 &&
        particle->GetAtomicMass() == 90) {
        return fKill;
    }

    // Optional unbiased acceptance cone filter for direct radioactive decay products
    // (parentID == 1, created by RadioactiveDecay process) before tracking starts.
    if (fConfig.decayConeCosMin > -1.0 && track->GetParentID() == 1) {
        const auto* creator = track->GetCreatorProcess();
        if (creator != nullptr) {
            const std::string& procName = creator->GetProcessName();
            if (procName.find("RadioactiveDecay") != std::string::npos) {
                const G4int pdg = particle->GetPDGEncoding();
                // Apply cone cut to beta electrons/positrons and decay gammas
                if (pdg == 11 || pdg == -11 || pdg == 22) {
                    if (track->GetMomentumDirection().z() < fConfig.decayConeCosMin) {
                        return fKill;
                    }
                }
            }
        }
    }

    return fUrgent;
}
