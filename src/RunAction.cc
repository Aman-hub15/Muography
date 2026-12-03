#include "RunAction.hh"

#include "DetectorConstruction.hh"

#include "G4GenericMessenger.hh"
#include "G4Run.hh"
#include "G4SystemOfUnits.hh"

#include <cmath>
#include <iomanip>

RunAction::RunAction(const DetectorConstruction* detector, PrimaryGeneratorAction* generator)
    : fDetector(detector), fGenerator(generator) {
  fMessenger = new G4GenericMessenger(this, "/muo/output/", "Output files");
  fMessenger->DeclareProperty("file", fFileName, "Output base name (writes _events/_hits/_geometry/_info.csv)");
}

RunAction::~RunAction() { delete fMessenger; }

void RunAction::BeginOfRunAction(const G4Run*) {
  fNHitRows = 0;
  fNAllLayers = 0;
  fEvents.open(fFileName + "_events.csv");
  fHits.open(fFileName + "_hits.csv");
  if (!fEvents || !fHits)
    G4Exception("RunAction::BeginOfRunAction", "MUO101", FatalException,
                ("Cannot open output files " + fFileName + "_*.csv").c_str());
  fEvents << "EventID,Charge,P_GeV,Zenith_rad,Phi_rad,GenX_m,GenY_m,NBars";
  for (G4int l = 0; l < cfg::kNLayers; ++l) fEvents << ",TrueL" << l << "_mm";
  fEvents << '\n' << std::setprecision(8);
  fHits << "EventID,Layer,Bar,Edep_MeV\n" << std::setprecision(6);
  WriteGeometry();
}

void RunAction::WriteEvent(G4int eventID, const PrimaryGeneratorAction::GenInfo& gen,
                           const std::map<G4int, G4double>& edep,
                           const std::array<G4double, cfg::kNLayers>& truth) {
  fEvents << eventID << ',' << gen.charge << ',' << gen.momentum / GeV << ',' << gen.zenith << ','
          << gen.phi << ',' << gen.position.x() / m << ',' << gen.position.y() / m << ',' << edep.size();
  G4int crossed = 0;
  for (G4int l = 0; l < cfg::kNLayers; ++l) {
    if (std::isnan(truth[l])) {
      fEvents << ",";
    } else {
      fEvents << ',' << truth[l] / mm;
      ++crossed;
    }
  }
  fEvents << '\n';
  if (crossed == cfg::kNLayers) ++fNAllLayers;
  for (const auto& [channel, e] : edep) {
    fHits << eventID << ',' << channel / cfg::kCopyStride << ',' << channel % cfg::kCopyStride << ',' << e / MeV << '\n';
    ++fNHitRows;
  }
}

void RunAction::WriteGeometry() const {
  std::ofstream g(fFileName + "_geometry.csv");
  g << "Layer,IsY,Z_mm,NBars,Pitch_mm,FirstCentre_mm,Thickness_mm,Shape,Scene,ActiveSize_mm\n";
  for (G4int l = 0; l < fDetector->NLayers(); ++l)
    g << l << ',' << DetectorConstruction::LayerIsY(l) << ',' << fDetector->LayerZ(l) / mm << ','
      << fDetector->NBars() << ',' << fDetector->Pitch() / mm << ',' << fDetector->BarCentre(0) / mm << ','
      << cfg::kBarThickness / mm << ',' << fDetector->GetShape() << ',' << fDetector->GetScene() << ','
      << fDetector->ActiveSize() / mm << '\n';
}

void RunAction::EndOfRunAction(const G4Run* run) {
  fEvents.close();
  fHits.close();
  const G4int n = run->GetNumberOfEvent();
  if (n == 0) return;
  const bool eco = fGenerator->GetSource() == PrimaryGeneratorAction::kEcoMug;
  const G4double live = eco ? fGenerator->EstimatedLiveTime(n) : 0.;
  std::ofstream info(fFileName + "_info.csv");
  info << "Source,NEvents,NAllLayers,Target,Shape,Scene,Loading,SkyArea_m2,LiveTime_s,GunP_GeV\n"
       << (eco ? "ecomug" : "gun") << ',' << n << ',' << fNAllLayers << ',' << fDetector->HasTarget() << ','
       << fDetector->GetShape() << ',' << fDetector->GetScene() << ','
       << fDetector->GetLoading() << ','
       << fGenerator->GetSkyArea() / m2 << ',' << std::setprecision(9) << live << ','
       << fGenerator->GetGunMomentum() / GeV << '\n';
  G4cout << "\n================ Run summary ================\n"
         << "  muons " << n << ", crossing all " << cfg::kNLayers << " layers " << fNAllLayers << " ("
         << 100. * fNAllLayers / n << " %)\n"
         << "  bar hit rows " << fNHitRows << "\n";
  if (eco) G4cout << "  exposure " << live << " s = " << live / 3600. << " h on " << fGenerator->GetSkyArea() / m2 << " m2\n";
  G4cout << "  wrote " << fFileName << "_{events,hits,geometry,info}.csv\n"
         << "=============================================\n" << G4endl;
}
