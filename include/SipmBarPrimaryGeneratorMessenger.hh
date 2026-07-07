#pragma once

#include <G4UImessenger.hh>

class G4UIdirectory;
class G4UIcmdWithADoubleAndUnit;
class G4UIcmdWithAnInteger;
class G4UIcmdWithAString;
class SipmBarPrimaryGeneratorAction;

class SipmBarPrimaryGeneratorMessenger : public G4UImessenger
{
 public:
  explicit SipmBarPrimaryGeneratorMessenger(
    SipmBarPrimaryGeneratorAction* action);
  ~SipmBarPrimaryGeneratorMessenger() override;

  void SetNewValue(G4UIcommand* command, G4String value) override;

 private:
  SipmBarPrimaryGeneratorAction* fAction;
  G4UIdirectory*              fDirectory;
  G4UIcmdWithADoubleAndUnit*  fImpactXCmd;
  G4UIcmdWithADoubleAndUnit*  fImpactYCmd;
  G4UIcmdWithAString*         fModeCmd;          // fixed | random | grid
  G4UIcmdWithAString*         fScopeCmd;         // single | all
  G4UIcmdWithAnInteger*       fEventsPerCellCmd;
  G4UIcmdWithADoubleAndUnit*  fGridStepCmd;
  G4UIcmdWithAString*         fSpotShapeCmd;     // full | disk
  G4UIcmdWithADoubleAndUnit*  fSpotRadiusCmd;    // disk radius (mm)
};