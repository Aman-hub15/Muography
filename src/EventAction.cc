#include "EventAction.hh"

#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"

#include "G4Event.hh"
#include "G4RunManager.hh"

#include <limits>

void EventAction::BeginOfEventAction(const G4Event*) {
  fEdep.clear();
  fTruthSum.fill(0.);
  fTruthLen.fill(0.);
}

void EventAction::EndOfEventAction(const G4Event* event) {
  const auto* gen = static_cast<const PrimaryGeneratorAction*>(
      G4RunManager::GetRunManager()->GetUserPrimaryGeneratorAction());
  std::array<G4double, cfg::kNLayers> truth{};
  for (G4int l = 0; l < cfg::kNLayers; ++l)
    truth[l] = (fTruthLen[l] > 0.) ? fTruthSum[l] / fTruthLen[l] : std::numeric_limits<G4double>::quiet_NaN();
  fRunAction->WriteEvent(event->GetEventID(), gen->GetLastGen(), fEdep, truth);
}
