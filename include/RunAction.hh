#ifndef MUO_RUN_ACTION_HH
#define MUO_RUN_ACTION_HH

#include "Config.hh"
#include "PrimaryGeneratorAction.hh"

#include "G4UserRunAction.hh"
#include "globals.hh"

#include <array>
#include <fstream>
#include <map>

class DetectorConstruction;
class G4GenericMessenger;

class RunAction : public G4UserRunAction {
 public:
  RunAction(const DetectorConstruction* detector, PrimaryGeneratorAction* generator);
  ~RunAction() override;

  void BeginOfRunAction(const G4Run* run) override;
  void EndOfRunAction(const G4Run* run) override;

  void WriteEvent(G4int eventID, const PrimaryGeneratorAction::GenInfo& gen,
                  const std::map<G4int, G4double>& edep, const std::array<G4double, cfg::kNLayers>& truth);

 private:
  void WriteGeometry() const;

  const DetectorConstruction* fDetector;
  PrimaryGeneratorAction* fGenerator;
  G4GenericMessenger* fMessenger = nullptr;
  G4String fFileName = "muotomo";
  std::ofstream fEvents, fHits;
  G4long fNHitRows = 0;
  G4int fNAllLayers = 0;
};

#endif
