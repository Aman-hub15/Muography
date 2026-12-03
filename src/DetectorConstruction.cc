#include "DetectorConstruction.hh"

#include "Config.hh"

#include "G4Box.hh"
#include "G4GenericMessenger.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4Trd.hh"
#include "G4Tubs.hh"

#include <algorithm>
#include <cmath>

DetectorConstruction::DetectorConstruction() {
  fMessenger = new G4GenericMessenger(this, "/muo/det/", "Tracker and target");
  auto& t = fMessenger->DeclareMethod("target", &DetectorConstruction::SetTarget, "1: target present, 0: none");
  t.SetParameterName("on", false);
  t.SetRange("on==0 || on==1");
  auto& b = fMessenger->DeclareMethod("barShape", &DetectorConstruction::SetShape, "rect or tri");
  b.SetParameterName("shape", false);
  b.SetCandidates("rect tri");
  auto& s = fMessenger->DeclareMethod("scene", &DetectorConstruction::SetScene,
                                      "block (Pb/Fe/water/air cubes) or cask (VSC-24 dry cask)");
  s.SetParameterName("scene", false);
  s.SetCandidates("block cask");
  auto& l = fMessenger->DeclareMethod("caskLoading", &DetectorConstruction::SetLoading,
                                      "full, column (x = -11 cm), one (assembly at -11,+11 cm), half (its +x half)");
  l.SetParameterName("loading", false);
  l.SetCandidates("full column one half");
}

DetectorConstruction::~DetectorConstruction() { delete fMessenger; }

G4bool DetectorConstruction::IsBar(const G4LogicalVolume* lv) const {
  return lv != nullptr && std::find(fBarLVs.begin(), fBarLVs.end(), lv) != fBarLVs.end();
}
G4bool DetectorConstruction::DropSecondaryAt(const G4ThreeVector& pos) const {
  if (!IsCask() || !fTarget) return false;
  return pos.perp() < cfg::kShieldRout && std::abs(pos.z()) < cfg::kCaskHalfZ &&
         pos.z() > -cfg::kCaskHalfZ + cfg::kKeepSecondariesBelow;
}

G4double DetectorConstruction::ActiveSize() const { return IsCask() ? cfg::kCaskActive : cfg::kBlockActive; }
G4double DetectorConstruction::PlaneZ(G4int plane) const {
  return IsCask() ? cfg::kCaskPlaneZ[plane] : cfg::kBlockPlaneZ[plane];
}
G4double DetectorConstruction::LayerZ(G4int layer) const {
  const G4double zc = PlaneZ(layer / 2);
  return LayerIsY(layer) ? zc - cfg::kLayerOffset : zc + cfg::kLayerOffset;
}
G4int DetectorConstruction::NLayers() const { return cfg::kNLayers; }
G4int DetectorConstruction::NBars() const {
  return IsTriangular() ? static_cast<G4int>(std::lround(2. * ActiveSize() / cfg::kTriBase)) - 1
                        : static_cast<G4int>(std::lround(ActiveSize() / cfg::kBarWidth));
}
G4double DetectorConstruction::Pitch() const { return IsTriangular() ? cfg::kTriPitch : cfg::kBarWidth; }
G4double DetectorConstruction::BarCentre(G4int bar) const {
  const G4double first = -0.5 * ActiveSize() + (IsTriangular() ? 0.5 * cfg::kTriBase : 0.5 * cfg::kBarWidth);
  return first + bar * Pitch();
}
G4double DetectorConstruction::KillZ() const { return LayerZ(NLayers() - 1) - 0.5 * cfg::kBarThickness - 1. * cm; }
G4double DetectorConstruction::KillR() const { return IsCask() ? 0.5 * ActiveSize() + 20. * cm : cfg::kBlockWorldHalf; }

void DetectorConstruction::SetTarget(G4int on) { fTarget = on; RequestRebuild(); }
void DetectorConstruction::SetShape(G4String shape) { fShape = shape; RequestRebuild(); }
void DetectorConstruction::SetScene(G4String scene) { fScene = scene; RequestRebuild(); }
void DetectorConstruction::SetLoading(G4String loading) { fLoading = loading; RequestRebuild(); }
void DetectorConstruction::RequestRebuild() {
  if (fConstructed) G4RunManager::GetRunManager()->ReinitializeGeometry(true);
}

G4VPhysicalVolume* DetectorConstruction::Construct() {
  auto* air = G4NistManager::Instance()->FindOrBuildMaterial("G4_AIR");
  const G4double wh = IsCask() ? cfg::kWorldHalf : cfg::kBlockWorldHalf;
  auto* worldLV = new G4LogicalVolume(new G4Box("World", wh, wh, wh), air, "World");
  auto* worldPV = new G4PVPlacement(nullptr, G4ThreeVector(), worldLV, "World", nullptr, false, 0, true);

  fBarLVs.fill(nullptr);
  PlaceBars(worldLV);
  if (fTarget) { if (IsCask()) PlaceCask(worldLV); else PlaceBlock(worldLV); }
  fConstructed = true;

  G4cout << "\n---- Geometry -------------------------------------------\n"
         << "  Scene  : " << fScene << (IsCask() ? " (VSC-24, loading " + fLoading + ")" : G4String("")) << "\n"
         << "  Tracker: " << ActiveSize() / cm << " x " << ActiveSize() / cm << " cm, planes at z = "
         << PlaneZ(0) / cm << ", " << PlaneZ(1) / cm << ", " << PlaneZ(2) / cm << ", " << PlaneZ(3) / cm << " cm\n"
         << "           " << NBars() << (IsTriangular() ? " triangular" : " rectangular") << " bars per layer, "
         << NLayers() * NBars() << " channels\n"
         << "  Target : " << (fTarget ? (IsCask() ? "VSC-24 cask, solid-lead assemblies" : "concrete block with 4 cubes") : "none")
         << "\n---------------------------------------------------------\n" << G4endl;
  return worldPV;
}

void DetectorConstruction::PlaceBars(G4LogicalVolume* world) {
  auto* scint = G4NistManager::Instance()->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");
  const G4double hl = 0.5 * ActiveSize(), hz = 0.5 * cfg::kBarThickness;
  if (IsTriangular()) {
    const G4double hb = 0.5 * cfg::kTriBase, a = cfg::kTriApex;
    fBarLVs[0] = new G4LogicalVolume(new G4Trd("TriXUp", hb, a, hl, hl, hz), scint, "TriXUp");
    fBarLVs[1] = new G4LogicalVolume(new G4Trd("TriXDown", a, hb, hl, hl, hz), scint, "TriXDown");
    fBarLVs[2] = new G4LogicalVolume(new G4Trd("TriYUp", hl, hl, hb, a, hz), scint, "TriYUp");
    fBarLVs[3] = new G4LogicalVolume(new G4Trd("TriYDown", hl, hl, a, hb, hz), scint, "TriYDown");
  } else {
    const G4double hw = 0.5 * cfg::kBarWidth;
    fBarLVs[0] = new G4LogicalVolume(new G4Box("BarX", hw, hl, hz), scint, "BarX");
    fBarLVs[1] = new G4LogicalVolume(new G4Box("BarY", hl, hw, hz), scint, "BarY");
  }
  for (G4int layer = 0; layer < NLayers(); ++layer) {
    const G4double z = LayerZ(layer);
    const G4bool isY = LayerIsY(layer);
    for (G4int bar = 0; bar < NBars(); ++bar) {
      const G4double c = BarCentre(bar);
      const G4ThreeVector pos = isY ? G4ThreeVector(0., c, z) : G4ThreeVector(c, 0., z);
      G4LogicalVolume* lv;
      if (IsTriangular()) {
        const G4bool up = (bar % 2 == 0);
        lv = isY ? (up ? fBarLVs[2] : fBarLVs[3]) : (up ? fBarLVs[0] : fBarLVs[1]);
      } else {
        lv = isY ? fBarLVs[1] : fBarLVs[0];
      }
      new G4PVPlacement(nullptr, pos, lv, "Bar", world, false, cfg::kCopyStride * layer + bar, false);
    }
  }
}

void DetectorConstruction::PlaceBlock(G4LogicalVolume* world) {
  auto* nist = G4NistManager::Instance();
  auto* blockLV = new G4LogicalVolume(new G4Box("Block", cfg::kBlockHalfXY, cfg::kBlockHalfXY, cfg::kBlockHalfZ),
                                      nist->FindOrBuildMaterial("G4_CONCRETE"), "Block");
  new G4PVPlacement(nullptr, G4ThreeVector(), blockLV, "Block", world, false, 0, true);
  struct Insert { const char* material; G4double x, y; };
  const G4double o = cfg::kInsertOffset;
  const Insert inserts[] = {{"G4_Pb", -o, +o}, {"G4_Fe", +o, +o}, {"G4_WATER", -o, -o}, {"G4_AIR", +o, -o}};
  auto* cube = new G4Box("Insert", cfg::kInsertHalf, cfg::kInsertHalf, cfg::kInsertHalf);
  for (const auto& in : inserts) {
    auto* lv = new G4LogicalVolume(cube, nist->FindOrBuildMaterial(in.material), in.material);
    new G4PVPlacement(nullptr, G4ThreeVector(in.x, in.y, 0.), lv, in.material, blockLV, false, 0, true);
  }
}

void DetectorConstruction::PlaceCask(G4LogicalVolume* world) {
  auto* nist = G4NistManager::Instance();
  auto* concrete = nist->FindOrBuildMaterial("G4_CONCRETE");
  auto* steel = nist->FindOrBuildMaterial("G4_STAINLESS-STEEL");
  auto* lead = nist->FindOrBuildMaterial("G4_Pb");
  auto* air = nist->FindOrBuildMaterial("G4_AIR");
  const G4double hzCav = 0.5 * cfg::kAssemblyLength, twopi = 360. * deg;

  auto* shieldLV = new G4LogicalVolume(new G4Tubs("Shield", cfg::kShieldRin, cfg::kShieldRout, cfg::kCaskHalfZ, 0., twopi),
                                       concrete, "Shield");
  new G4PVPlacement(nullptr, G4ThreeVector(), shieldLV, "Shield", world, false, 0, true);
  auto* lidCLV = new G4LogicalVolume(new G4Tubs("LidConcrete", 0., cfg::kShieldRin, 0.5 * cfg::kLidConcrete, 0., twopi),
                                     concrete, "LidConcrete");
  auto* lidSLV = new G4LogicalVolume(new G4Tubs("LidSteel", 0., cfg::kCanisterRout, 0.5 * cfg::kLidSteel, 0., twopi),
                                     steel, "LidSteel");
  const G4double zC = hzCav + cfg::kLidSteel + 0.5 * cfg::kLidConcrete, zS = hzCav + 0.5 * cfg::kLidSteel;
  for (G4int s : {+1, -1}) {
    new G4PVPlacement(nullptr, G4ThreeVector(0., 0., s * zC), lidCLV, "LidConcrete", world, false, s > 0 ? 0 : 1, true);
    new G4PVPlacement(nullptr, G4ThreeVector(0., 0., s * zS), lidSLV, "LidSteel", world, false, s > 0 ? 0 : 1, true);
  }
  auto* canLV = new G4LogicalVolume(new G4Tubs("Canister", cfg::kCanisterRin, cfg::kCanisterRout, hzCav, 0., twopi),
                                    steel, "Canister");
  new G4PVPlacement(nullptr, G4ThreeVector(), canLV, "Canister", world, false, 0, true);
  auto* cavLV = new G4LogicalVolume(new G4Tubs("Cavity", 0., cfg::kCanisterRin, hzCav, 0., twopi), air, "Cavity");
  new G4PVPlacement(nullptr, G4ThreeVector(), cavLV, "Cavity", world, false, 0, true);

  const G4double h = 0.5 * cfg::kAssemblySide;
  auto* fullLV = new G4LogicalVolume(new G4Box("Assembly", h, h, hzCav), lead, "Assembly");
  auto* halfLV = new G4LogicalVolume(new G4Box("HalfAssembly", 0.5 * h, h, hzCav), lead, "HalfAssembly");
  const G4int counts[6] = {2, 4, 6, 6, 4, 2};
  G4int copy = 0, placed = 0;
  for (G4int r = 0; r < 6; ++r) {
    const G4double y = (2.5 - r) * cfg::kAssemblyPitch;
    for (G4int k = 0; k < counts[r]; ++k) {
      const G4double x = (k - 0.5 * (counts[r] - 1)) * cfg::kAssemblyPitch;
      const G4bool inColumn = std::abs(x - cfg::kAnomalyX) < 1. * mm;
      const G4bool isAnomaly = inColumn && std::abs(y - cfg::kAnomalyY) < 1. * mm;
      if (fLoading == "column" && inColumn) continue;
      if (fLoading == "one" && isAnomaly) continue;
      if (fLoading == "half" && isAnomaly) {
        new G4PVPlacement(nullptr, G4ThreeVector(x - 0.5 * h, y, 0.), halfLV, "HalfAssembly", cavLV, false, copy++, true);
        ++placed;
        continue;
      }
      new G4PVPlacement(nullptr, G4ThreeVector(x, y, 0.), fullLV, "Assembly", cavLV, false, copy++, true);
      ++placed;
    }
  }
  G4cout << "  VSC-24 loading '" << fLoading << "': " << placed << " lead assemblies placed (24 when full)" << G4endl;
}
