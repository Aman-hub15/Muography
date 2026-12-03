#include "ActionInitialization.hh"

#include "EventAction.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "StackingAction.hh"
#include "SteppingAction.hh"

void ActionInitialization::Build() const {
  auto* generator = new PrimaryGeneratorAction();
  SetUserAction(generator);
  auto* runAction = new RunAction(fDetector, generator);
  SetUserAction(runAction);
  auto* eventAction = new EventAction(runAction);
  SetUserAction(eventAction);
  SetUserAction(new SteppingAction(eventAction, fDetector));
  SetUserAction(new StackingAction(fDetector));
}
