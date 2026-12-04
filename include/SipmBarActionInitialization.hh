#pragma once

#include <G4VUserActionInitialization.hh>

class SipmBarDetectorConstruction;

// Creates the user actions: run action on the master; generator, run,
// event and stepping actions on each worker.
class SipmBarActionInitialization : public G4VUserActionInitialization
{
 public:
  explicit SipmBarActionInitialization(SipmBarDetectorConstruction* detector);
  ~SipmBarActionInitialization() override = default;

  void BuildForMaster() const override;
  void Build() const override;

 private:
  SipmBarDetectorConstruction* fDetector;
};
