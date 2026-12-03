#ifndef MUO_EVENT_ACTION_HH
#define MUO_EVENT_ACTION_HH

#include "Config.hh"

#include "G4UserEventAction.hh"
#include "globals.hh"

#include <array>
#include <map>

class RunAction;

class EventAction : public G4UserEventAction {
 public:
  explicit EventAction(RunAction* runAction) : fRunAction(runAction) {}

  void BeginOfEventAction(const G4Event* event) override;
  void EndOfEventAction(const G4Event* event) override;

  void AddEdep(G4int channel, G4double edep) { fEdep[channel] += edep; }
  void AddTruth(G4int layer, G4double coord, G4double length) {
    fTruthSum[layer] += coord * length;
    fTruthLen[layer] += length;
  }

 private:
  RunAction* fRunAction;
  std::map<G4int, G4double> fEdep;
  std::array<G4double, cfg::kNLayers> fTruthSum{};
  std::array<G4double, cfg::kNLayers> fTruthLen{};
};

#endif
