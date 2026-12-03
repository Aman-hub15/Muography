#ifndef MUO_DETECTOR_CONSTRUCTION_HH
#define MUO_DETECTOR_CONSTRUCTION_HH

#include "G4ThreeVector.hh"
#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

#include <array>

class G4GenericMessenger;
class G4LogicalVolume;

class DetectorConstruction : public G4VUserDetectorConstruction {
 public:
  DetectorConstruction();
  ~DetectorConstruction() override;

  G4VPhysicalVolume* Construct() override;

  G4bool IsBar(const G4LogicalVolume* lv) const;
  G4bool DropSecondaryAt(const G4ThreeVector& pos) const;

  G4bool HasTarget() const { return fTarget != 0; }
  G4bool IsTriangular() const { return fShape == "tri"; }
  G4bool IsCask() const { return fScene == "cask"; }
  const G4String& GetShape() const { return fShape; }
  const G4String& GetScene() const { return fScene; }
  const G4String& GetLoading() const { return fLoading; }

  static G4bool LayerIsY(G4int layer) { return layer % 2 == 1; }
  G4double ActiveSize() const;
  G4double PlaneZ(G4int plane) const;
  G4double LayerZ(G4int layer) const;
  G4int NLayers() const;
  G4int NBars() const;
  G4double Pitch() const;
  G4double BarCentre(G4int bar) const;
  G4double KillZ() const;
  G4double KillR() const;

  void SetTarget(G4int on);
  void SetShape(G4String shape);
  void SetScene(G4String scene);
  void SetLoading(G4String loading);

 private:
  void PlaceBars(G4LogicalVolume* world);
  void PlaceBlock(G4LogicalVolume* world);
  void PlaceCask(G4LogicalVolume* world);
  void RequestRebuild();

  G4GenericMessenger* fMessenger = nullptr;
  G4int fTarget = 1;
  G4String fShape = "rect";
  G4String fScene = "block";
  G4String fLoading = "full";
  G4bool fConstructed = false;
  std::array<G4LogicalVolume*, 4> fBarLVs{};
};

#endif
