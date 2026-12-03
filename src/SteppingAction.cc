#include "SteppingAction.hh"

#include "Config.hh"
#include "DetectorConstruction.hh"
#include "EventAction.hh"

#include "G4LogicalVolume.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VTouchable.hh"

#include <cmath>

void SteppingAction::UserSteppingAction(const G4Step* step) {
  const G4ThreeVector& post = step->GetPostStepPoint()->GetPosition();
  if (post.z() < fDetector->KillZ() || std::abs(post.x()) > fDetector->KillR() ||
      std::abs(post.y()) > fDetector->KillR()) {
    step->GetTrack()->SetTrackStatus(fStopAndKill);
  }
  const G4StepPoint* pre = step->GetPreStepPoint();
  const G4VPhysicalVolume* vol = pre->GetPhysicalVolume();
  if (vol == nullptr || !fDetector->IsBar(vol->GetLogicalVolume())) return;

  const G4int channel = pre->GetTouchable()->GetCopyNumber();
  const G4double edep = step->GetTotalEnergyDeposit();
  if (edep > 0.) fEventAction->AddEdep(channel, edep);

  if (step->GetTrack()->GetTrackID() == 1) {
    const G4int layer = channel / cfg::kCopyStride;
    const G4ThreeVector mid = 0.5 * (pre->GetPosition() + step->GetPostStepPoint()->GetPosition());
    fEventAction->AddTruth(layer, DetectorConstruction::LayerIsY(layer) ? mid.y() : mid.x(),
                           step->GetStepLength());
  }
}
