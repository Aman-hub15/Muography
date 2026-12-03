#include "PrimaryGeneratorAction.hh"

#include "Config.hh"
#include "EcoMug.h"

#include "G4Event.hh"
#include "G4Exception.hh"
#include "G4GenericMessenger.hh"
#include "G4MuonMinus.hh"
#include "G4MuonPlus.hh"
#include "G4ParticleGun.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"

#include <cmath>

PrimaryGeneratorAction::PrimaryGeneratorAction()
    : fGun(new G4ParticleGun(1)),
      fEcoMug(std::make_unique<EcoMug>()),
      fGunMomentum(cfg::kDefaultGunMomentum),
      fGunCharge(cfg::kDefaultGunCharge),
      fSkySize(cfg::kDefaultSkySize),
      fSkyHeight(cfg::kDefaultSkyHeight),
      fMinP(cfg::kDefaultMinP),
      fMaxP(cfg::kDefaultMaxP),
      fMaxZenith(cfg::kDefaultMaxZenith),
      fEcoMugSeed(cfg::kDefaultEcoMugSeed) {
  fSourceMsg = new G4GenericMessenger(this, "/muo/source/", "Muon source");
  auto& type = fSourceMsg->DeclareMethod("type", &PrimaryGeneratorAction::SetSourceType,
                                         "gun (fixed momentum, vertical) or ecomug (cosmic)");
  type.SetParameterName("type", false);
  type.SetCandidates("gun ecomug");

  fGunMsg = new G4GenericMessenger(this, "/muo/gun/", "Fixed-momentum muon gun");
  auto& p = fGunMsg->DeclareMethodWithUnit("momentum", "GeV", &PrimaryGeneratorAction::SetGunMomentum,
                                           "Muon momentum |p| (GeV means GeV/c)");
  p.SetParameterName("p", false);
  p.SetRange("p>0.");
  auto& q = fGunMsg->DeclareMethod("charge", &PrimaryGeneratorAction::SetGunCharge, "-1 (mu-) or +1 (mu+)");
  q.SetParameterName("q", false);
  auto& sp = fGunMsg->DeclarePropertyWithUnit("spread", "m", fGunSpread,
                                              "Side of the square the gun covers (0: pencil beam at x = y = 0)");
  sp.SetParameterName("side", false);
  sp.SetRange("side>=0.");
  fGunHeight = cfg::kGunHeight;
  auto& h = fGunMsg->DeclarePropertyWithUnit("height", "m", fGunHeight, "Start height z of the gun");
  h.SetParameterName("z", false);

  fEcoMsg = new G4GenericMessenger(this, "/muo/ecomug/", "EcoMug cosmic-muon source");
  fEcoMsg->DeclareMethodWithUnit("skySize", "m", &PrimaryGeneratorAction::SetSkySize,
                                 "Side of the square generation plane");
  fEcoMsg->DeclareMethodWithUnit("height", "m", &PrimaryGeneratorAction::SetSkyHeight,
                                 "z position of the generation plane");
  fEcoMsg->DeclareMethodWithUnit("minMomentum", "GeV", &PrimaryGeneratorAction::SetMinMomentum,
                                 "Lowest generated |p|");
  fEcoMsg->DeclareMethodWithUnit("maxMomentum", "GeV", &PrimaryGeneratorAction::SetMaxMomentum,
                                 "Highest generated |p|");
  fEcoMsg->DeclareMethodWithUnit("maxZenith", "deg", &PrimaryGeneratorAction::SetMaxZenith,
                                 "Largest zenith angle");
  fEcoMsg->DeclareMethod("seed", &PrimaryGeneratorAction::SetEcoMugSeed,
                         "EcoMug seed (>0 reproducible, 0 random)");
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() {
  delete fGun;
  delete fSourceMsg;
  delete fGunMsg;
  delete fEcoMsg;
}

void PrimaryGeneratorAction::SetSourceType(G4String type) {
  fSource = (type == "ecomug") ? kEcoMug : kGun;
}

void PrimaryGeneratorAction::SetGunCharge(G4int charge) {
  if (charge != 1 && charge != -1) {
    G4Exception("PrimaryGeneratorAction::SetGunCharge", "MUO010", JustWarning,
                "Charge must be +1 or -1; unchanged.");
    return;
  }
  fGunCharge = charge;
}

void PrimaryGeneratorAction::ConfigureEcoMug() {
  fEcoMug->SetUseSky();
  fEcoMug->SetSkySize({{fSkySize / m, fSkySize / m}});
  fEcoMug->SetSkyCenterPosition({{0., 0., fSkyHeight / m}});
  fEcoMug->SetMinimumMomentum(fMinP / GeV);
  fEcoMug->SetMaximumMomentum(fMaxP / GeV);
  fEcoMug->SetMaximumTheta(fMaxZenith / rad);
  fDirty = false;
  if (fSeedDirty) {
    if (fEcoMugSeed > 0) fEcoMug->SetSeed(static_cast<std::uint64_t>(fEcoMugSeed));
    fSeedDirty = false;
  }
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
  if (fSource == kEcoMug) {
    if (fDirty || fSeedDirty) ConfigureEcoMug();
    fEcoMug->Generate();

    const auto& pos = fEcoMug->GetGenerationPosition();
    const G4double p = fEcoMug->GetGenerationMomentum() * GeV;
    const G4double th = fEcoMug->GetGenerationTheta();
    const G4double ph = fEcoMug->GetGenerationPhi();
    const G4ThreeVector dir(std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th));

    fLast.source = kEcoMug;
    fLast.charge = fEcoMug->GetCharge();
    fLast.momentum = p;
    fLast.zenith = pi - th;
    fLast.phi = ph;
    fLast.position = G4ThreeVector(pos[0] * m, pos[1] * m, pos[2] * m);
    fGun->SetParticleMomentumDirection(dir);
  } else {
    fLast.source = kGun;
    fLast.charge = fGunCharge;
    fLast.momentum = fGunMomentum;
    fLast.zenith = 0.;
    fLast.phi = 0.;
    G4double x = 0., y = 0.;
    if (fGunSpread > 0.) {
      x = (G4UniformRand() - 0.5) * fGunSpread;
      y = (G4UniformRand() - 0.5) * fGunSpread;
    }
    fLast.position = G4ThreeVector(x, y, fGunHeight);
    fGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., -1.));
  }

  G4ParticleDefinition* muon = (fLast.charge > 0)
                                   ? static_cast<G4ParticleDefinition*>(G4MuonPlus::Definition())
                                   : static_cast<G4ParticleDefinition*>(G4MuonMinus::Definition());
  fGun->SetParticleDefinition(muon);
  const G4double mass = muon->GetPDGMass();
  fGun->SetParticleEnergy(std::sqrt(fLast.momentum * fLast.momentum + mass * mass) - mass);
  fGun->SetParticlePosition(fLast.position);
  fGun->GeneratePrimaryVertex(event);
}

G4double PrimaryGeneratorAction::EstimatedLiveTime(G4int n) {
  if (fDirty || fSeedDirty) ConfigureEcoMug();
  return fEcoMug->GetEstimatedTime(n);
}
