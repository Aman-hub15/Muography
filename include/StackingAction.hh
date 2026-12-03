#ifndef MUO_STACKING_ACTION_HH
#define MUO_STACKING_ACTION_HH

#include "G4UserStackingAction.hh"
#include "globals.hh"

class DetectorConstruction;
class G4GenericMessenger;

class StackingAction : public G4UserStackingAction {
 public:
  explicit StackingAction(const DetectorConstruction* detector);
  ~StackingAction() override;
  G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track* track) override;

 private:
  const DetectorConstruction* fDetector;
  G4GenericMessenger* fMessenger = nullptr;
  G4bool fKillSecondaries = false;
};

#endif
