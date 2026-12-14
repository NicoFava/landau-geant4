#include "ActionInitialization.hh"
#include "DetectorConstruction.hh"
#include "EventAction.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "StackingAction.hh"
#include "StackingMessenger.hh"
#include "SteppingAction.hh"

ActionInitialization::ActionInitialization(const DetectorConstruction* detector)
    : fDetector(detector),
      fStackingMessenger(std::make_unique<StackingMessenger>(fStackingConfig)) {}

ActionInitialization::~ActionInitialization() = default;

void ActionInitialization::BuildForMaster() const {
    SetUserAction(new RunAction());
}

void ActionInitialization::Build() const {
    SetUserAction(new PrimaryGeneratorAction());
    SetUserAction(new RunAction());

    auto* eventAction = new EventAction();
    SetUserAction(eventAction);
    SetUserAction(new SteppingAction(fDetector, eventAction));
    SetUserAction(new StackingAction(fStackingConfig));
}
