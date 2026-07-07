#include "SipmBarActionInitialization.hh"

#include "SipmBarDetectorConstruction.hh"
#include "SipmBarEventAction.hh"
#include "SipmBarPrimaryGeneratorAction.hh"
#include "SipmBarRunAction.hh"
#include "SipmBarSteppingAction.hh"

SipmBarActionInitialization::SipmBarActionInitialization(
  SipmBarDetectorConstruction* detector)
  : G4VUserActionInitialization(), fDetector(detector)
{
}

void SipmBarActionInitialization::BuildForMaster() const
{
  SetUserAction(new SipmBarRunAction(fDetector->GetSipmCount()));
}

void SipmBarActionInitialization::Build() const
{
  auto* generator = new SipmBarPrimaryGeneratorAction(fDetector);
  SetUserAction(generator);

  auto* runAction = new SipmBarRunAction(fDetector->GetSipmCount());
  SetUserAction(runAction);

  auto* eventAction = new SipmBarEventAction(generator, fDetector->GetSipmCount());
  SetUserAction(eventAction);

  SetUserAction(new SipmBarSteppingAction());
}