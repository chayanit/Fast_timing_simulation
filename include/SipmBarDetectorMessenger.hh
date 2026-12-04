#pragma once

#include <G4UImessenger.hh>

class G4UIdirectory;
class G4UIcmdWithAnInteger;
class G4UIcmdWithADoubleAndUnit;
class G4UIcmdWithADouble;
class G4UIcmdWithABool;
class G4UIcmdWithAString;
class G4UIcommand;
class SipmBarDetectorConstruction;

// Geometry commands: /sipm/det/, /sipm/socket/, /sipm/map/,
// /sipm/tungsten/ and /sipm/scoring/.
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
  G4UIcmdWithADoubleAndUnit*   fHexSideCmd;
  G4UIcmdWithADoubleAndUnit*   fHexFlatToFlatCmd;
  G4UIcommand*                 fPlaneTypeCmd;
  G4UIcmdWithABool*            fSipmEnableCmd;

  // ---- Edge reflector / top-bottom mirrors ----
  G4UIcmdWithAString*          fSideFinishCmd;
  G4UIcmdWithADouble*          fSideReflCmd;
  G4UIcmdWithADouble*          fFaceReflCmd;

  // ---- Single-SiPM socket ----
  G4UIdirectory*               fSocketDirectory;
  G4UIcmdWithABool*            fSocketEnableCmd;
  G4UIcmdWithADoubleAndUnit*   fSocketDepthCmd;
  G4UIcmdWithADoubleAndUnit*   fSocketSipmThickCmd;
  G4UIcmdWithADoubleAndUnit*   fSocketGlueThickCmd;
  G4UIcmdWithADoubleAndUnit*   fSocketSizeXCmd;
  G4UIcmdWithADoubleAndUnit*   fSocketSizeYCmd;
  G4UIcmdWithADoubleAndUnit*   fSocketActiveXCmd;
  G4UIcmdWithADoubleAndUnit*   fSocketActiveYCmd;

  // ---- Active area of the strip SiPMs (no socket) ----
  G4UIcmdWithADoubleAndUnit*   fStripActiveXCmd;
  G4UIcmdWithADoubleAndUnit*   fStripActiveYCmd;
  G4UIcmdWithADoubleAndUnit*   fSideContactGapCmd;

  // ---- Photon arrival map ----
  G4UIdirectory*               fMapDirectory;
  G4UIcmdWithABool*            fMapEnableCmd;
  G4UIcmdWithADoubleAndUnit*   fMapBinSizeCmd;
  G4UIcmdWithADoubleAndUnit*   fMapSkinCmd;
  G4UIcmdWithADoubleAndUnit*   fMapWindowCmd;
  G4UIcmdWithABool*            fMapRepeatsCmd;
  G4UIcmdWithABool*            fMapPdeCmd;
  G4UIcmdWithABool*            fMapRecordPosCmd;
  G4UIcmdWithAnInteger*        fMapPrescaleCmd;

  // ---- Tungsten converter ----
  G4UIcmdWithABool*            fTungstenEnableCmd;
  G4UIcmdWithADouble*          fTungstenThicknessCmd;
  G4UIcmdWithADoubleAndUnit*   fTungstenGapCmd;
  G4UIcmdWithADoubleAndUnit*   fTungstenMarginCmd;
  G4UIcmdWithADoubleAndUnit*   fTungstenX0Cmd;

  // ---- Scoring plane (post-tungsten) ----
  G4UIcmdWithABool*            fScoringEnableCmd;
  G4UIcmdWithABool*            fScoringMultiplicityCmd;
  G4UIcmdWithABool*            fScoringTransverseCmd;
  G4UIcmdWithABool*            fScoringNeutralsCmd;
};