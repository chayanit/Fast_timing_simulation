#pragma once

#include <G4UImessenger.hh>

class G4UIdirectory;
class G4UIcmdWithAnInteger;
class G4UIcmdWithADoubleAndUnit;
class G4UIcmdWithADouble;
class G4UIcmdWithABool;
class G4UIcommand;
class SipmBarDetectorConstruction;

class SipmBarDetectorMessenger : public G4UImessenger
{
 public:
  explicit SipmBarDetectorMessenger(SipmBarDetectorConstruction* det);
  ~SipmBarDetectorMessenger() override;

  void SetNewValue(G4UIcommand* command, G4String value) override;

 private:
  SipmBarDetectorConstruction* fDetector;
  G4UIdirectory*               fDirectory;
  G4UIcmdWithAnInteger*        fNumPlanesCmd;
  G4UIcmdWithAnInteger*        fNumRingsCmd;
  G4UIcmdWithADoubleAndUnit*   fPlaneSpacingCmd;
  G4UIcmdWithADoubleAndUnit*   fHexThicknessCmd;
  G4UIcommand*                 fPlaneTypeCmd;

  // ---- Tungsten converter ----
  G4UIcmdWithABool*            fTungstenEnableCmd;
  G4UIcmdWithADouble*          fTungstenThicknessCmd;
  G4UIcmdWithADoubleAndUnit*   fTungstenGapCmd;
  G4UIcmdWithADoubleAndUnit*   fTungstenMarginCmd;
  G4UIcmdWithADoubleAndUnit*   fTungstenX0Cmd;
};