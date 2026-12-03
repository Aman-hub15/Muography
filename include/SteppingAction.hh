#ifndef MUO_STEPPING_ACTION_HH
#define MUO_STEPPING_ACTION_HH

#include "G4UserSteppingAction.hh"

class DetectorConstruction;
class EventAction;

class SteppingAction : public G4UserSteppingAction {
 public:
  SteppingAction(EventAction* eventAction, const DetectorConstruction* detector)
      : fEventAction(eventAction), fDetector(detector) {}
  void UserSteppingAction(const G4Step* step) override;

 private:
  EventAction* fEventAction;
  const DetectorConstruction* fDetector;
};

#endif
