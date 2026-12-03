#include "StackingAction.hh"

#include "DetectorConstruction.hh"

#include "G4GenericMessenger.hh"
#include "G4Track.hh"

StackingAction::StackingAction(const DetectorConstruction* detector) : fDetector(detector) {
  fMessenger = new G4GenericMessenger(this, "/muo/", "Stacking");
  fMessenger->DeclareProperty("killSecondaries", fKillSecondaries, "Drop all secondaries (debugging)");
}

StackingAction::~StackingAction() { delete fMessenger; }

G4ClassificationOfNewTrack StackingAction::ClassifyNewTrack(const G4Track* track) {
  if (track->GetParentID() == 0) return fUrgent;
  if (fKillSecondaries) return fKill;
  if (fDetector->DropSecondaryAt(track->GetPosition())) return fKill;
  return fUrgent;
}
