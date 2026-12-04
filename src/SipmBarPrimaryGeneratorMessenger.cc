#include "SipmBarPrimaryGeneratorMessenger.hh"
#include "SipmBarPrimaryGeneratorAction.hh"

#include <G4SystemOfUnits.hh>
#include <G4UIcmdWithADoubleAndUnit.hh>
#include <G4UIcmdWithAnInteger.hh>
#include <G4UIcmdWithAString.hh>
#include <G4UIdirectory.hh>

SipmBarPrimaryGeneratorMessenger::SipmBarPrimaryGeneratorMessenger(
  SipmBarPrimaryGeneratorAction* action)
  : G4UImessenger(), fAction(action)
{
  fDirectory = new G4UIdirectory("/sipm/gun/");
  fDirectory->SetGuidance("Control primary gun parameters for the SiPM bar.");

  fImpactXCmd = new G4UIcmdWithADoubleAndUnit("/sipm/gun/impactX", this);
  fImpactXCmd->SetGuidance("Set the muon impact X position (used in fixed mode).");
  fImpactXCmd->SetParameterName("x", false);
  fImpactXCmd->SetDefaultUnit("mm");
  fImpactXCmd->AvailableForStates(G4State_Idle);

  fImpactYCmd = new G4UIcmdWithADoubleAndUnit("/sipm/gun/impactY", this);
  fImpactYCmd->SetGuidance("Set the muon impact Y position (used in fixed mode).");
  fImpactYCmd->SetParameterName("y", false);
  fImpactYCmd->SetDefaultUnit("mm");
  fImpactYCmd->AvailableForStates(G4State_Idle);

  fModeCmd = new G4UIcmdWithAString("/sipm/gun/mode", this);
  fModeCmd->SetGuidance("Choose impact-point mode: fixed | random | grid");
  fModeCmd->SetGuidance("  fixed  : use /sipm/gun/impactX, /sipm/gun/impactY");
  fModeCmd->SetGuidance("  random : sample uniformly inside the central hex cell");
  fModeCmd->SetGuidance("  grid   : scan grid cells, fEventsPerCell each");
  fModeCmd->SetParameterName("mode", false);
  fModeCmd->SetCandidates("fixed random grid");
  fModeCmd->AvailableForStates(G4State_Idle, G4State_PreInit);

  fScopeCmd = new G4UIcmdWithAString("/sipm/gun/scope", this);
  fScopeCmd->SetGuidance("Grid scan scope: single | all");
  fScopeCmd->SetGuidance("  single : only the central hexagonal cell (default)");
  fScopeCmd->SetGuidance("  all    : every hexagon in the honeycomb (multi-cell)");
  fScopeCmd->SetParameterName("scope", false);
  fScopeCmd->SetCandidates("single all");
  fScopeCmd->AvailableForStates(G4State_Idle, G4State_PreInit);

  fEventsPerCellCmd = new G4UIcmdWithAnInteger("/sipm/gun/eventsPerCell", this);
  fEventsPerCellCmd->SetGuidance("Events per grid cell in grid mode.");
  fEventsPerCellCmd->SetParameterName("n", false);
  fEventsPerCellCmd->SetRange("n>=1");
  fEventsPerCellCmd->AvailableForStates(G4State_Idle, G4State_PreInit);

  fVerticesPerEventCmd =
    new G4UIcmdWithAnInteger("/sipm/gun/verticesPerEvent", this);
  fVerticesPerEventCmd->SetGuidance(
    "How many grid points to fire SIMULTANEOUSLY in one event.");
  fVerticesPerEventCmd->SetGuidance(
    "  1 : one point per event, round robin (default, original behaviour)");
  fVerticesPerEventCmd->SetGuidance(
    "  N : N distinct points in the same event, all sharing t = 0");
  fVerticesPerEventCmd->SetGuidance(
    "  0 : every grid point in the same event");
  fVerticesPerEventCmd->SetGuidance(
    "Each 150 GeV muon through a 10 mm tile makes ~20 000 optical photons, "
    "so a fine grid with 0 is not a runnable configuration - see the "
    "warning the gun prints above ~50 vertices.");
  fVerticesPerEventCmd->SetParameterName("n", false);
  fVerticesPerEventCmd->SetRange("n>=0");
  fVerticesPerEventCmd->AvailableForStates(G4State_Idle, G4State_PreInit);

  fGridStepCmd = new G4UIcmdWithADoubleAndUnit("/sipm/gun/gridStep", this);
  fGridStepCmd->SetGuidance("Grid step size in grid mode.");
  fGridStepCmd->SetParameterName("s", false);
  fGridStepCmd->SetDefaultUnit("mm");
  fGridStepCmd->AvailableForStates(G4State_Idle, G4State_PreInit);

  fSpotShapeCmd = new G4UIcmdWithAString("/sipm/gun/spotShape", this);
  fSpotShapeCmd->SetGuidance("Beam-spot shape in random mode: full | disk");
  fSpotShapeCmd->SetGuidance("  full : uniform over the whole hexagon face (~5.85 cm^2)");
  fSpotShapeCmd->SetGuidance("  disk : uniform in a disk of /sipm/gun/spotRadius, centred on the cell");
  fSpotShapeCmd->SetParameterName("shape", false);
  fSpotShapeCmd->SetCandidates("full disk");
  fSpotShapeCmd->AvailableForStates(G4State_Idle, G4State_PreInit);

  fSpotRadiusCmd = new G4UIcmdWithADoubleAndUnit("/sipm/gun/spotRadius", this);
  fSpotRadiusCmd->SetGuidance("Beam-spot radius for disk shape. "
                             "r = 8 mm gives ~2 cm^2; r = 7.98 mm is exactly 2 cm^2.");
  fSpotRadiusCmd->SetParameterName("r", false);
  fSpotRadiusCmd->SetDefaultUnit("mm");
  fSpotRadiusCmd->SetRange("r>0.");
  fSpotRadiusCmd->AvailableForStates(G4State_Idle, G4State_PreInit);
}

SipmBarPrimaryGeneratorMessenger::~SipmBarPrimaryGeneratorMessenger()
{
  delete fImpactXCmd;
  delete fImpactYCmd;
  delete fModeCmd;
  delete fScopeCmd;
  delete fEventsPerCellCmd;
  delete fVerticesPerEventCmd;
  delete fGridStepCmd;
  delete fSpotShapeCmd;
  delete fSpotRadiusCmd;
  delete fDirectory;
}

void SipmBarPrimaryGeneratorMessenger::SetNewValue(G4UIcommand* command,
                                                    G4String value)
{
  if (command == fImpactXCmd) {
    fAction->SetImpactPoint(fImpactXCmd->GetNewDoubleValue(value),
                            fAction->GetImpactPoint().y());
  }
  else if (command == fImpactYCmd) {
    fAction->SetImpactPoint(fAction->GetImpactPoint().x(),
                            fImpactYCmd->GetNewDoubleValue(value));
  }
  else if (command == fModeCmd) {
    if (value == "fixed")       fAction->SetMode(SipmBarPrimaryGeneratorAction::kFixed);
    else if (value == "random") fAction->SetMode(SipmBarPrimaryGeneratorAction::kRandom);
    else if (value == "grid")   fAction->SetMode(SipmBarPrimaryGeneratorAction::kGrid);
  }
  else if (command == fScopeCmd) {
    if (value == "single")   fAction->SetGridScope(SipmBarPrimaryGeneratorAction::kSingleCell);
    else if (value == "all") fAction->SetGridScope(SipmBarPrimaryGeneratorAction::kAllCells);
  }
  else if (command == fEventsPerCellCmd) {
    fAction->SetEventsPerCell(fEventsPerCellCmd->GetNewIntValue(value));
  }
  else if (command == fVerticesPerEventCmd) {
    fAction->SetVerticesPerEvent(fVerticesPerEventCmd->GetNewIntValue(value));
  }
  else if (command == fGridStepCmd) {
    fAction->SetGridStep(fGridStepCmd->GetNewDoubleValue(value));
  }
  else if (command == fSpotShapeCmd) {
    if (value == "full")      fAction->SetSpotShape(SipmBarPrimaryGeneratorAction::kSpotFull);
    else if (value == "disk") fAction->SetSpotShape(SipmBarPrimaryGeneratorAction::kSpotDisk);
  }
  else if (command == fSpotRadiusCmd) {
    fAction->SetSpotRadius(fSpotRadiusCmd->GetNewDoubleValue(value));
  }
}