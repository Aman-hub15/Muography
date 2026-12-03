#ifndef MUO_ACTION_INITIALIZATION_HH
#define MUO_ACTION_INITIALIZATION_HH

#include "G4VUserActionInitialization.hh"

class DetectorConstruction;

class ActionInitialization : public G4VUserActionInitialization {
 public:
  explicit ActionInitialization(const DetectorConstruction* detector) : fDetector(detector) {}
  void Build() const override;

 private:
  const DetectorConstruction* fDetector;
};

#endif
