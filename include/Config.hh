#ifndef MUO_CONFIG_HH
#define MUO_CONFIG_HH

#include "G4SystemOfUnits.hh"
#include "globals.hh"

namespace cfg {

inline constexpr G4double kWorldHalf = 6.0 * m;
inline constexpr G4double kBlockWorldHalf = 2.0 * m;

inline constexpr G4int    kNPlanes = 4;
inline constexpr G4int    kNLayers = 2 * kNPlanes;
inline constexpr G4double kBarThickness = 1.0 * cm;
inline constexpr G4double kLayerGap = 1.0 * mm;
inline constexpr G4double kLayerOffset = 0.5 * (kBarThickness + kLayerGap);
inline constexpr G4double kBarWidth = 1.0 * cm;
inline constexpr G4double kTriBase = 2.0 * cm;
inline constexpr G4double kTriPitch = 0.5 * kTriBase;
inline constexpr G4double kTriApex = 0.;
inline constexpr G4int    kCopyStride = 1000;

inline constexpr G4double kBlockActive = 60.0 * cm;
inline constexpr G4double kBlockPlaneZ[kNPlanes] = {50. * cm, 20. * cm, -20. * cm, -50. * cm};
inline constexpr G4double kBlockHalfXY = 20.0 * cm;
inline constexpr G4double kBlockHalfZ  = 10.0 * cm;
inline constexpr G4double kInsertHalf  = 5.0 * cm;
inline constexpr G4double kInsertOffset = 10.0 * cm;

inline constexpr G4double kCaskActive = 400.0 * cm;
inline constexpr G4double kCaskPlaneZ[kNPlanes] = {300. * cm, 270. * cm, -270. * cm, -300. * cm};
inline constexpr G4double kAssemblySide = 21.0 * cm;
inline constexpr G4double kAssemblyPitch = 22.0 * cm;
inline constexpr G4double kAssemblyLength = 361.0 * cm;
inline constexpr G4double kCanisterRin = 77.0 * cm, kCanisterRout = 79.5 * cm;
inline constexpr G4double kShieldRin = 89.5 * cm, kShieldRout = 167.5 * cm;
inline constexpr G4double kLidSteel = 2.5 * cm, kLidConcrete = 41.5 * cm;
inline constexpr G4double kCaskHalfZ = 0.5 * kAssemblyLength + kLidSteel + kLidConcrete;
inline constexpr G4double kAnomalyX = -11.0 * cm, kAnomalyY = 11.0 * cm;
inline constexpr G4double kKeepSecondariesBelow = 10.0 * cm;

inline constexpr G4double kGunHeight        = 3.06 * m;
inline constexpr G4double kDefaultGunMomentum = 3.0 * GeV;
inline constexpr G4int    kDefaultGunCharge = -1;
inline constexpr G4double kDefaultSkySize   = 4.0 * m;
inline constexpr G4double kDefaultSkyHeight = 3.06 * m;
inline constexpr G4double kDefaultMinP      = 0.01 * GeV;
inline constexpr G4double kDefaultMaxP      = 1000. * GeV;
inline constexpr G4double kDefaultMaxZenith = 90. * deg;
inline constexpr G4int    kDefaultEcoMugSeed = 2026;
inline constexpr long     kDefaultGeant4Seed = 20261028;

static_assert(kBlockPlaneZ[1] - kLayerOffset - 0.5 * kBarThickness > kBlockHalfZ, "block: upper tracker hits target");
static_assert(kBlockPlaneZ[2] + kLayerOffset + 0.5 * kBarThickness < -kBlockHalfZ, "block: lower tracker hits target");
static_assert(kCaskPlaneZ[1] - kLayerOffset - 0.5 * kBarThickness > kCaskHalfZ, "cask: upper tracker hits cask");
static_assert(kCaskPlaneZ[2] + kLayerOffset + 0.5 * kBarThickness < -kCaskHalfZ, "cask: lower tracker hits cask");
static_assert(kCaskActive / kBarWidth < kCopyStride, "copy-number stride too small");
static_assert(2.5 * kAssemblyPitch + 0.5 * kAssemblySide < kCanisterRin, "assemblies outside canister");

}

#endif
