#pragma once

#include <G4UImessenger.hh>

#include <vector>

class G4UIdirectory;
class G4UIcommand;
class G4UIcmdWithABool;
class G4UIcmdWithADouble;
class G4UIcmdWithADoubleAndUnit;
class G4UIcmdWithAString;
class SipmBarDetectorConstruction;

// Commands /sipm/optics/... (scintillator and optical parameters) plus
// /sipm/det/faceReflector and faceGap; all before /run/initialize.
// Every command with its default: macros/physics/physics_reference.mac.
class SipmBarOpticsMessenger : public G4UImessenger
{
 public:
  explicit SipmBarOpticsMessenger(SipmBarDetectorConstruction* det);
  ~SipmBarOpticsMessenger() override;

  void SetNewValue(G4UIcommand* command, G4String value) override;

 private:
  struct PerScint {
    G4UIdirectory*             dir       = nullptr;
    G4UIcmdWithADouble*        yield     = nullptr;
    G4UIcmdWithADoubleAndUnit* riseTime  = nullptr;
    G4UIcmdWithADoubleAndUnit* decayTime = nullptr;
    G4UIcmdWithADouble*        birks     = nullptr;
    G4UIcmdWithADoubleAndUnit* absLength = nullptr;
  };
  void MakePerScint(PerScint& c, const G4String& tag, const G4String& label);

  SipmBarDetectorConstruction* fDetector;
  G4UIdirectory*               fDir;
  PerScint                     fEJ200, fEJ204;
  G4UIcmdWithABool*            fDispersionCmd;
  G4UIcmdWithABool*            fSelfAbsCmd;
  G4UIcmdWithABool*            fBirksEnableCmd;
  G4UIcmdWithABool*            fDecayEnableCmd;
  G4UIcmdWithAString*          fEmissionModelCmd;
  G4UIcommand*                 fCascadeTauCmd;
  G4UIcmdWithADoubleAndUnit*   fSptrSigmaCmd;
  G4UIcmdWithADouble*          fWlsQYCmd;
  G4UIcmdWithADoubleAndUnit*   fWlsEdgeCmd;
  G4UIcmdWithADoubleAndUnit*   fRoughnessCmd;
  G4UIcmdWithADouble*          fPdeScaleCmd;
  G4UIcmdWithADouble*          fGlueIndexCmd;
  G4UIcmdWithADouble*          fWindowIndexCmd;
  G4UIcmdWithADoubleAndUnit*   fFaceGapCmd;
  G4UIcmdWithAString*          fFaceReflCmd;
  G4UIcmdWithAString*          fTeflonModelCmd;
  G4UIcmdWithADouble*          fTeflonIndexCmd;
  G4UIcmdWithADoubleAndUnit*   fTeflonRoughCmd;
  G4UIcmdWithADouble*          fEsrReflCmd;
  G4UIcmdWithADoubleAndUnit*   fEsrCutoffCmd;
  G4UIcmdWithAString*          fPdeModelCmd;
  G4UIcmdWithAString*          fPdeFileCmd;
  G4UIcmdWithABool*            fPdeWindowCmd;
  G4UIcmdWithADouble*          fOvervoltageCmd;
};