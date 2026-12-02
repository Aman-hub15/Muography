// =============================================================================
// muotomo.cc  -  Part 1: muon scattering tomography with a rectangular-bar
// tracker, EcoMug cosmic muons, no momentum information.
//   ./muotomo macro.mac        (batch)        ./muotomo   (interactive, vis.mac)
// Physics as validated in Week 1: FTFP_BERT + EM option 4.
// =============================================================================
#include "ActionInitialization.hh"
#include "Config.hh"
#include "DetectorConstruction.hh"

#include "FTFP_BERT.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4RunManagerFactory.hh"
#include "G4UIExecutive.hh"
#include "G4UImanager.hh"
#include "G4VisExecutive.hh"
#include "Randomize.hh"

int main(int argc, char** argv) {
  G4UIExecutive* ui = (argc == 1) ? new G4UIExecutive(argc, argv) : nullptr;
  G4Random::setTheEngine(new CLHEP::MixMaxRng);
  G4Random::setTheSeed(cfg::kDefaultGeant4Seed);

  auto* runManager = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);
  auto* detector = new DetectorConstruction();
  runManager->SetUserInitialization(detector);
  auto* physics = new FTFP_BERT(0);
  physics->ReplacePhysics(new G4EmStandardPhysics_option4());
  runManager->SetUserInitialization(physics);
  runManager->SetUserInitialization(new ActionInitialization(detector));

  auto* uiManager = G4UImanager::GetUIpointer();
  if (ui == nullptr) {
    uiManager->ApplyCommand(G4String("/control/execute ") + argv[1]);
  } else {
    auto* vis = new G4VisExecutive("Quiet");
    vis->Initialize();
    uiManager->ApplyCommand("/control/execute vis.mac");
    ui->SessionStart();
    delete ui;
    delete vis;
  }
  delete runManager;
  return 0;
}
