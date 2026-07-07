#include "SipmBarDetectorMessenger.hh"
#include "SipmBarDetectorConstruction.hh"

#include <G4UIcmdWithAnInteger.hh>
#include <G4UIcmdWithADoubleAndUnit.hh>
#include <G4UIcmdWithADouble.hh>
#include <G4UIcmdWithABool.hh>
#include <G4UIcommand.hh>
#include <G4UIparameter.hh>
#include <G4UIdirectory.hh>

#include <sstream>

SipmBarDetectorMessenger::SipmBarDetectorMessenger(
  SipmBarDetectorConstruction* det)
  : G4UImessenger(), fDetector(det)
{
  fDirectory = new G4UIdirectory("/sipm/det/");
  fDirectory->SetGuidance("Configure detector geometry.");

  fNumPlanesCmd = new G4UIcmdWithAnInteger("/sipm/det/numPlanes", this);
  fNumPlanesCmd->SetGuidance("Number of timing planes (1-10).");
  fNumPlanesCmd->SetParameterName("n", false);
  fNumPlanesCmd->SetRange("n>=1 && n<=10");
  fNumPlanesCmd->AvailableForStates(G4State_PreInit);

  fNumRingsCmd = new G4UIcmdWithAnInteger("/sipm/det/numRings", this);
  fNumRingsCmd->SetGuidance(
    "Honeycomb rings: 0=1cell, 1=7cells, 2=19cells, 3=37cells ...");
  fNumRingsCmd->SetParameterName("r", false);
  fNumRingsCmd->SetRange("r>=0 && r<=10");
  fNumRingsCmd->AvailableForStates(G4State_PreInit);

  fPlaneSpacingCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/det/planeSpacing", this);
  fPlaneSpacingCmd->SetGuidance("Center-to-center spacing between planes.");
  fPlaneSpacingCmd->SetParameterName("s", false);
  fPlaneSpacingCmd->SetDefaultUnit("mm");
  fPlaneSpacingCmd->AvailableForStates(G4State_PreInit);

  fHexThicknessCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/det/hexThickness", this);
  fHexThicknessCmd->SetGuidance("Scintillator tile thickness.");
  fHexThicknessCmd->SetParameterName("t", false);
  fHexThicknessCmd->SetDefaultUnit("mm");
  fHexThicknessCmd->AvailableForStates(G4State_PreInit);

  fPlaneTypeCmd = new G4UIcommand("/sipm/det/planeType", this);
  fPlaneTypeCmd->SetGuidance(
    "Set scintillator type: /sipm/det/planeType <index> <EJ200|EJ204>");
  auto* p1 = new G4UIparameter("planeIndex", 'i', false);
  fPlaneTypeCmd->SetParameter(p1);
  auto* p2 = new G4UIparameter("type", 's', false);
  fPlaneTypeCmd->SetParameter(p2);
  fPlaneTypeCmd->AvailableForStates(G4State_PreInit);

  // ---- Tungsten converter directory --------------------------------------
  fTungstenEnableCmd = new G4UIcmdWithABool("/sipm/tungsten/enable", this);
  fTungstenEnableCmd->SetGuidance(
    "Enable/disable the upstream tungsten converter plate.");
  fTungstenEnableCmd->SetParameterName("on", true);
  fTungstenEnableCmd->SetDefaultValue(true);
  fTungstenEnableCmd->AvailableForStates(G4State_PreInit);

  fTungstenThicknessCmd =
    new G4UIcmdWithADouble("/sipm/tungsten/thicknessX0", this);
  fTungstenThicknessCmd->SetGuidance(
    "Tungsten plate thickness in radiation lengths (X0). "
    "1 X0 ~ 3.5 mm of W. e.g. 1.0 or 3.0");
  fTungstenThicknessCmd->SetParameterName("nX0", false);
  fTungstenThicknessCmd->SetRange("nX0>=0.");
  fTungstenThicknessCmd->AvailableForStates(G4State_PreInit);

  fTungstenGapCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/tungsten/gap", this);
  fTungstenGapCmd->SetGuidance(
    "Longitudinal gap between the plate back face and the cell front face.");
  fTungstenGapCmd->SetParameterName("g", false);
  fTungstenGapCmd->SetDefaultUnit("mm");
  fTungstenGapCmd->SetRange("g>=0.");
  fTungstenGapCmd->AvailableForStates(G4State_PreInit);

  fTungstenMarginCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/tungsten/margin", this);
  fTungstenMarginCmd->SetGuidance(
    "Transverse margin added beyond the honeycomb extent, per side. "
    "The plate half-size = honeycombExtent + margin, so it always covers "
    "the whole cell array (1 cell, 7-cell test beam, or larger).");
  fTungstenMarginCmd->SetParameterName("m", false);
  fTungstenMarginCmd->SetDefaultUnit("mm");
  fTungstenMarginCmd->SetRange("m>=0.");
  fTungstenMarginCmd->AvailableForStates(G4State_PreInit);

  fTungstenX0Cmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/tungsten/radiationLength", this);
  fTungstenX0Cmd->SetGuidance(
    "Override the tungsten radiation length used to convert X0 -> mm "
    "(default 3.5 mm).");
  fTungstenX0Cmd->SetParameterName("x0", false);
  fTungstenX0Cmd->SetDefaultUnit("mm");
  fTungstenX0Cmd->SetRange("x0>0.");
  fTungstenX0Cmd->AvailableForStates(G4State_PreInit);
}

SipmBarDetectorMessenger::~SipmBarDetectorMessenger()
{
  delete fNumPlanesCmd;
  delete fNumRingsCmd;
  delete fPlaneSpacingCmd;
  delete fHexThicknessCmd;
  delete fPlaneTypeCmd;
  delete fTungstenEnableCmd;
  delete fTungstenThicknessCmd;
  delete fTungstenGapCmd;
  delete fTungstenMarginCmd;
  delete fTungstenX0Cmd;
  delete fDirectory;
}

void SipmBarDetectorMessenger::SetNewValue(G4UIcommand* command,
                                            G4String value)
{
  if (command == fNumPlanesCmd)
    fDetector->SetNumPlanes(fNumPlanesCmd->GetNewIntValue(value));
  else if (command == fNumRingsCmd)
    fDetector->SetNumRings(fNumRingsCmd->GetNewIntValue(value));
  else if (command == fPlaneSpacingCmd)
    fDetector->SetPlaneSpacing(fPlaneSpacingCmd->GetNewDoubleValue(value));
  else if (command == fHexThicknessCmd)
    fDetector->SetHexThickness(fHexThicknessCmd->GetNewDoubleValue(value));
  else if (command == fPlaneTypeCmd) {
    G4int idx;
    G4String type;
    std::istringstream is(value);
    is >> idx >> type;
    fDetector->SetPlaneType(idx, type);
  }
  else if (command == fTungstenEnableCmd)
    fDetector->SetTungstenEnabled(fTungstenEnableCmd->GetNewBoolValue(value));
  else if (command == fTungstenThicknessCmd)
    fDetector->SetTungstenThicknessX0(
        fTungstenThicknessCmd->GetNewDoubleValue(value));
  else if (command == fTungstenGapCmd)
    fDetector->SetTungstenGap(fTungstenGapCmd->GetNewDoubleValue(value));
  else if (command == fTungstenMarginCmd)
    fDetector->SetTungstenMargin(fTungstenMarginCmd->GetNewDoubleValue(value));
  else if (command == fTungstenX0Cmd)
    fDetector->SetTungstenRadiationLength(
        fTungstenX0Cmd->GetNewDoubleValue(value));
}