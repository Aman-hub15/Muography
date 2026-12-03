#ifndef MUO_PRIMARY_GENERATOR_ACTION_HH
#define MUO_PRIMARY_GENERATOR_ACTION_HH

#include "G4ThreeVector.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "globals.hh"

#include <memory>

class EcoMug;
class G4Event;
class G4GenericMessenger;
class G4ParticleGun;

class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction {
 public:
  enum Source { kGun = 0, kEcoMug = 1 };

  struct GenInfo {
    G4int source = kGun;
    G4int charge = -1;
    G4double momentum = 0.;
    G4double zenith = 0.;
    G4double phi = 0.;
    G4ThreeVector position;
  };

  PrimaryGeneratorAction();
  ~PrimaryGeneratorAction() override;

  void GeneratePrimaries(G4Event* event) override;

  const GenInfo& GetLastGen() const { return fLast; }
  Source GetSource() const { return fSource; }
  G4double GetGunMomentum() const { return fGunMomentum; }
  G4int GetGunCharge() const { return fGunCharge; }

  G4double GetSkyArea() const { return fSkySize * fSkySize; }
  G4double GetMinMomentum() const { return fMinP; }
  G4double GetMaxZenith() const { return fMaxZenith; }
  G4int GetEcoMugSeed() const { return fEcoMugSeed; }
  G4double EstimatedLiveTime(G4int n);

 private:
  void ConfigureEcoMug();
  void SetSourceType(G4String type);
  void SetGunCharge(G4int charge);
  void SetGunMomentum(G4double p) { fGunMomentum = p; }
  void SetSkySize(G4double v) { fSkySize = v; fDirty = true; }
  void SetSkyHeight(G4double v) { fSkyHeight = v; fDirty = true; }
  void SetMinMomentum(G4double v) { fMinP = v; fDirty = true; }
  void SetMaxMomentum(G4double v) { fMaxP = v; fDirty = true; }
  void SetMaxZenith(G4double v) { fMaxZenith = v; fDirty = true; }
  void SetEcoMugSeed(G4int s) { fEcoMugSeed = s; fSeedDirty = true; }

  G4ParticleGun* fGun = nullptr;
  std::unique_ptr<EcoMug> fEcoMug;
  G4GenericMessenger* fSourceMsg = nullptr;
  G4GenericMessenger* fGunMsg = nullptr;
  G4GenericMessenger* fEcoMsg = nullptr;

  Source fSource = kGun;
  G4double fGunMomentum;
  G4int fGunCharge;
  G4double fGunSpread = 0.;
  G4double fGunHeight = 0.;
  G4double fSkySize, fSkyHeight, fMinP, fMaxP, fMaxZenith;
  G4int fEcoMugSeed;
  G4bool fDirty = true;
  G4bool fSeedDirty = true;
  GenInfo fLast;
};

#endif
