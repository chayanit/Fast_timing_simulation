#include "SipmBarDetectorMessenger.hh"
#include "SipmBarDetectorConstruction.hh"

#include <G4UIcmdWithAnInteger.hh>
#include <G4UIcmdWithADoubleAndUnit.hh>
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
}

SipmBarDetectorMessenger::~SipmBarDetectorMessenger()
{
  delete fNumPlanesCmd;
  delete fNumRingsCmd;
  delete fPlaneSpacingCmd;
  delete fHexThicknessCmd;
  delete fPlaneTypeCmd;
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
}