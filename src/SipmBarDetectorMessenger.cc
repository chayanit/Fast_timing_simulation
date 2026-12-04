#include "SipmBarDetectorMessenger.hh"
#include "SipmBarDetectorConstruction.hh"

#include <G4UIcmdWithAnInteger.hh>
#include <G4UIcmdWithADoubleAndUnit.hh>
#include <G4UIcmdWithADouble.hh>
#include <G4UIcmdWithABool.hh>
#include <G4UIcmdWithAString.hh>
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

  fHexSideCmd = new G4UIcmdWithADoubleAndUnit("/sipm/det/hexSide", this);
  fHexSideCmd->SetGuidance(
    "Hexagon side length = centre-to-vertex distance (default 15 mm). "
    "Vertex-to-vertex (along x) is 2*side; flat-to-flat (along y) is "
    "sqrt(3)*side. Overrides an earlier /sipm/det/hexFlatToFlat.");
  fHexSideCmd->SetParameterName("s", false);
  fHexSideCmd->SetDefaultUnit("mm");
  fHexSideCmd->SetRange("s>0.");
  fHexSideCmd->AvailableForStates(G4State_PreInit);

  fHexFlatToFlatCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/det/hexFlatToFlat", this);
  fHexFlatToFlatCmd->SetGuidance(
    "Hexagon size given as the flat-to-flat distance (default 25.98 mm, "
    "i.e. 15 mm side). Overrides an earlier /sipm/det/hexSide.");
  fHexFlatToFlatCmd->SetParameterName("f", false);
  fHexFlatToFlatCmd->SetDefaultUnit("mm");
  fHexFlatToFlatCmd->SetRange("f>0.");
  fHexFlatToFlatCmd->AvailableForStates(G4State_PreInit);

  fPlaneTypeCmd = new G4UIcommand("/sipm/det/planeType", this);
  fPlaneTypeCmd->SetGuidance(
    "Set scintillator type: /sipm/det/planeType <index> <EJ200|EJ204>");
  auto* p1 = new G4UIparameter("planeIndex", 'i', false);
  fPlaneTypeCmd->SetParameter(p1);
  auto* p2 = new G4UIparameter("type", 's', false);
  fPlaneTypeCmd->SetParameter(p2);
  fPlaneTypeCmd->AvailableForStates(G4State_PreInit);

  fSipmEnableCmd = new G4UIcmdWithABool("/sipm/det/sipmEnable", this);
  fSipmEnableCmd->SetGuidance(
    "Build the SiPM array (true) or leave the tile bare (false).");
  fSipmEnableCmd->SetGuidance(
    "Disabling it also replaces the top mirror's sensor slot with an "
    "uncut hexagon, so the reflector stays complete - otherwise the "
    "photon map would describe a tile with a hole in its mirror.");
  fSipmEnableCmd->SetParameterName("on", true);
  fSipmEnableCmd->SetDefaultValue(true);
  fSipmEnableCmd->AvailableForStates(G4State_PreInit);

  // ---- Reflector on the tile's side faces (edges) -------------------------
  fSideFinishCmd = new G4UIcmdWithAString("/sipm/det/sideFinish", this);
  fSideFinishCmd->SetGuidance(
    "Reflector on the tile's side faces (edges):");
  fSideFinishCmd->SetGuidance(
    "  teflon (default): PTFE tape behind a 10 um air gap (TIR first); "
    "model set by /sipm/optics/teflonModel (fresnel default, lambertian old).");
  fSideFinishCmd->SetGuidance(
    "  paint : diffuse white paint in optical contact, no air gap, no TIR.");
  fSideFinishCmd->SetGuidance(
    "  sheet : specular reflector, constant R, behind a 10 um air gap.");
  fSideFinishCmd->SetGuidance(
    "  esr   : 3M ESR behind the air gap, R(lambda) with 395 nm cut-off.");
  fSideFinishCmd->SetGuidance(
    "  aluminium : aluminium behind the air gap, complex index "
    "(R depends on angle and wavelength).");
  fSideFinishCmd->SetParameterName("finish", false);
  fSideFinishCmd->SetCandidates("teflon paint sheet esr aluminium aluminum");
  fSideFinishCmd->AvailableForStates(G4State_PreInit);

  fSideReflCmd = new G4UIcmdWithADouble("/sipm/det/sideReflectivity", this);
  fSideReflCmd->SetGuidance(
    "Hemispherical reflectance of the edge reflector for teflon, paint and "
    "sheet (default 0.95). Not used by esr and aluminium.");
  fSideReflCmd->SetParameterName("R", false);
  fSideReflCmd->SetRange("R>=0. && R<=1.");
  fSideReflCmd->AvailableForStates(G4State_PreInit);

  fFaceReflCmd = new G4UIcmdWithADouble("/sipm/det/faceReflectivity", this);
  fFaceReflCmd->SetGuidance(
    "Reflectivity of the top/bottom reflector for faceReflector flat and "
    "teflon (default 0.80). Not used by esr and aluminium.");
  fFaceReflCmd->SetParameterName("R", false);
  fFaceReflCmd->SetRange("R>=0. && R<=1.");
  fFaceReflCmd->AvailableForStates(G4State_PreInit);

  // ---- Single-SiPM socket (PreInit only) ---------------------------------
  fSocketDirectory = new G4UIdirectory("/sipm/socket/");
  fSocketDirectory->SetGuidance(
    "One SiPM glued into a pocket at the centre of each tile's +z face "
    "(replaces the 8-SiPM strip).");

  fSocketEnableCmd = new G4UIcmdWithABool("/sipm/socket/enable", this);
  fSocketEnableCmd->SetGuidance(
    "true: single SiPM in a socket at the cell centre. "
    "false (default): original 8-SiPM strip on the top face.");
  fSocketEnableCmd->SetParameterName("on", true);
  fSocketEnableCmd->SetDefaultValue(true);
  fSocketEnableCmd->AvailableForStates(G4State_PreInit);

  fSocketDepthCmd = new G4UIcmdWithADoubleAndUnit("/sipm/socket/depth", this);
  fSocketDepthCmd->SetGuidance("Depth of the pocket into the tile (default 1.3 mm).");
  fSocketDepthCmd->SetParameterName("d", false);
  fSocketDepthCmd->SetDefaultUnit("mm");
  fSocketDepthCmd->SetRange("d>0.");
  fSocketDepthCmd->AvailableForStates(G4State_PreInit);

  fSocketSipmThickCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/socket/sipmThickness", this);
  fSocketSipmThickCmd->SetGuidance("SiPM package thickness (default 1.35 mm).");
  fSocketSipmThickCmd->SetParameterName("t", false);
  fSocketSipmThickCmd->SetDefaultUnit("mm");
  fSocketSipmThickCmd->SetRange("t>0.");
  fSocketSipmThickCmd->AvailableForStates(G4State_PreInit);

  fSocketGlueThickCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/socket/glueThickness", this);
  fSocketGlueThickCmd->SetGuidance(
    "Optical glue film between the pocket floor and the SiPM, n = 1.58 "
    "(default 0.05 mm). 0 = SiPM rests directly on the scintillator.");
  fSocketGlueThickCmd->SetParameterName("g", false);
  fSocketGlueThickCmd->SetDefaultUnit("mm");
  fSocketGlueThickCmd->SetRange("g>=0.");
  fSocketGlueThickCmd->AvailableForStates(G4State_PreInit);

  fSocketSizeXCmd = new G4UIcmdWithADoubleAndUnit("/sipm/socket/sipmSizeX", this);
  fSocketSizeXCmd->SetGuidance(
    "SiPM package (and pocket) size along x (default 4.2 mm).");
  fSocketSizeXCmd->SetParameterName("sx", false);
  fSocketSizeXCmd->SetDefaultUnit("mm");
  fSocketSizeXCmd->SetRange("sx>0.");
  fSocketSizeXCmd->AvailableForStates(G4State_PreInit);

  fSocketSizeYCmd = new G4UIcmdWithADoubleAndUnit("/sipm/socket/sipmSizeY", this);
  fSocketSizeYCmd->SetGuidance(
    "SiPM package (and pocket) size along y (default 3.0 mm).");
  fSocketSizeYCmd->SetParameterName("sy", false);
  fSocketSizeYCmd->SetDefaultUnit("mm");
  fSocketSizeYCmd->SetRange("sy>0.");
  fSocketSizeYCmd->AvailableForStates(G4State_PreInit);

  fSocketActiveXCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/socket/activeSizeX", this);
  fSocketActiveXCmd->SetGuidance(
    "Effective photosensitive area along x, centred on the SiPM's bottom "
    "face (default 3.0 mm). Photons hitting the package "
    "outside it are absorbed, not counted.");
  fSocketActiveXCmd->SetParameterName("ax", false);
  fSocketActiveXCmd->SetDefaultUnit("mm");
  fSocketActiveXCmd->SetRange("ax>0.");
  fSocketActiveXCmd->AvailableForStates(G4State_PreInit);

  fSocketActiveYCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/socket/activeSizeY", this);
  fSocketActiveYCmd->SetGuidance(
    "Effective photosensitive area along y, centred on the SiPM's bottom "
    "face (default 3.0 mm).");
  fSocketActiveYCmd->SetParameterName("ay", false);
  fSocketActiveYCmd->SetDefaultUnit("mm");
  fSocketActiveYCmd->SetRange("ay>0.");
  fSocketActiveYCmd->AvailableForStates(G4State_PreInit);

  // ---- Active area of the strip SiPMs (no socket) -------------------------
  fStripActiveXCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/det/stripActiveSizeX", this);
  fStripActiveXCmd->SetGuidance(
    "8-SiPM strip (no socket): effective photosensitive area along x, "
    "centred. Setting X or Y counts only photons entering the bottom face "
    "inside that area. 0 (default) = whole package.");
  fStripActiveXCmd->SetParameterName("ax", false);
  fStripActiveXCmd->SetDefaultUnit("mm");
  fStripActiveXCmd->SetRange("ax>=0.");
  fStripActiveXCmd->AvailableForStates(G4State_PreInit);

  fStripActiveYCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/det/stripActiveSizeY", this);
  fStripActiveYCmd->SetGuidance(
    "As stripActiveSizeX, along y. 0 (default) = whole package.");
  fStripActiveYCmd->SetParameterName("ay", false);
  fStripActiveYCmd->SetDefaultUnit("mm");
  fStripActiveYCmd->SetRange("ay>=0.");
  fStripActiveYCmd->AvailableForStates(G4State_PreInit);

  fSideContactGapCmd =
    new G4UIcmdWithADoubleAndUnit("/sipm/det/sideContactGap", this);
  fSideContactGapCmd->SetGuidance(
    "Side wrap (teflon, sheet, esr, aluminium) in NEAR CONTACT with the "
    "plastic through an air film of this thickness: light beyond the "
    "critical angle can leak through the film (frustrated total internal "
    "reflection). 0 (default) = old model, wrap behind a 10 um air volume, "
    "no leak. Typical: 0.1-1 um. Ignored for paint.");
  fSideContactGapCmd->SetParameterName("d", false);
  fSideContactGapCmd->SetDefaultUnit("um");
  fSideContactGapCmd->SetRange("d>=0.");
  fSideContactGapCmd->AvailableForStates(G4State_PreInit);

  // ---- Photon arrival map (PreInit only) ----------------------------------
  fMapDirectory = new G4UIdirectory("/sipm/map/");
  fMapDirectory->SetGuidance(
    "Binned map of optical photons arriving at the tile's +z face.");

  fMapEnableCmd = new G4UIcmdWithABool("/sipm/map/enable", this);
  fMapEnableCmd->SetGuidance("Enable the photon arrival map.");
  fMapEnableCmd->SetParameterName("on", true);
  fMapEnableCmd->SetDefaultValue(true);
  fMapEnableCmd->AvailableForStates(G4State_PreInit);

  fMapBinSizeCmd = new G4UIcmdWithADoubleAndUnit("/sipm/map/binSize", this);
  fMapBinSizeCmd->SetGuidance(
    "Square bin size for the arrival map. 3 mm gives a 10x10 grid spanning "
    "30 x 30 mm; the hexagon's bounding box is 30 x 25.98 mm, so the grid "
    "overshoots in y and the outermost bins are only partly covered.");
  fMapBinSizeCmd->SetParameterName("b", false);
  fMapBinSizeCmd->SetDefaultUnit("mm");
  fMapBinSizeCmd->SetRange("b>0.");
  fMapBinSizeCmd->AvailableForStates(G4State_PreInit);

  fMapSkinCmd = new G4UIcmdWithADoubleAndUnit("/sipm/map/skinThickness", this);
  fMapSkinCmd->SetGuidance(
    "Thickness of the sensitive slab carved off the tile's +z face. Same "
    "material as the tile with no optical surface between them, so the "
    "light transport is unchanged; keep it thin.");
  fMapSkinCmd->SetParameterName("t", false);
  fMapSkinCmd->SetDefaultUnit("mm");
  fMapSkinCmd->SetRange("t>0.");
  fMapSkinCmd->AvailableForStates(G4State_PreInit);

  fMapWindowCmd = new G4UIcmdWithADoubleAndUnit("/sipm/map/timeWindow", this);
  fMapWindowCmd->SetGuidance(
    "Coincidence window, measured from the moment the primary ENTERS the "
    "tile (not from the gun's t=0).");
  fMapWindowCmd->SetParameterName("w", false);
  fMapWindowCmd->SetDefaultUnit("ns");
  fMapWindowCmd->SetRange("w>0.");
  fMapWindowCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fMapRepeatsCmd = new G4UIcmdWithABool("/sipm/map/countRepeats", this);
  fMapRepeatsCmd->SetGuidance(
    "false (default): count each photon once, on its first arrival. "
    "true: count every arrival, so a photon that total-internally-reflects "
    "and comes back is counted again.");
  fMapRepeatsCmd->SetParameterName("on", true);
  fMapRepeatsCmd->SetDefaultValue(false);
  fMapRepeatsCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fMapPdeCmd = new G4UIcmdWithABool("/sipm/map/applyPDE", this);
  fMapPdeCmd->SetGuidance(
    "Weight arrivals by the SiPM PDE curve. Off by default: the raw "
    "arrival map is the geometry-only quantity you want for choosing a "
    "sensor position.");
  fMapPdeCmd->SetParameterName("on", true);
  fMapPdeCmd->SetDefaultValue(false);
  fMapPdeCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fMapRecordPosCmd = new G4UIcmdWithABool("/sipm/map/recordPositions", this);
  fMapRecordPosCmd->SetGuidance(
    "Also write the RAW (x, y, t) of arriving photons, un-binned, plus the "
    "(x, y) of the muon that produced each one.");
  fMapRecordPosCmd->SetGuidance(
    "Lets you re-bin at any cell size offline and split the map by impact "
    "point. Thinned by /sipm/map/positionPrescale - leaving that at 1 "
    "would write ~10^9 rows for a full run.");
  fMapRecordPosCmd->SetParameterName("on", true);
  fMapRecordPosCmd->SetDefaultValue(true);
  fMapRecordPosCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fMapPrescaleCmd = new G4UIcmdWithAnInteger("/sipm/map/positionPrescale", this);
  fMapPrescaleCmd->SetGuidance(
    "Keep 1 arrival in every N when recordPositions is on. Deterministic "
    "(every Nth), so the sample is unbiased in arrival time - unlike "
    "keeping the first N, which would only ever show the earliest light.");
  fMapPrescaleCmd->SetParameterName("n", false);
  fMapPrescaleCmd->SetRange("n>=1");
  fMapPrescaleCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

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

  // ---- Scoring plane (also usable after /run/initialize) -----------------
  fScoringEnableCmd = new G4UIcmdWithABool("/sipm/scoring/enable", this);
  fScoringEnableCmd->SetGuidance(
    "Master switch for the post-tungsten scoring plane.");
  fScoringEnableCmd->SetParameterName("on", true);
  fScoringEnableCmd->SetDefaultValue(true);
  fScoringEnableCmd->AvailableForStates(G4State_Idle, G4State_PreInit);

  fScoringMultiplicityCmd =
    new G4UIcmdWithABool("/sipm/scoring/countMultiplicity", this);
  fScoringMultiplicityCmd->SetGuidance(
    "Write the per-event charged-particle multiplicity.");
  fScoringMultiplicityCmd->SetParameterName("on", true);
  fScoringMultiplicityCmd->SetDefaultValue(true);
  fScoringMultiplicityCmd->AvailableForStates(G4State_Idle, G4State_PreInit);

  fScoringTransverseCmd =
    new G4UIcmdWithABool("/sipm/scoring/countTransverse", this);
  fScoringTransverseCmd->SetGuidance(
    "Write the (x,y) crossing position of every charged track.");
  fScoringTransverseCmd->SetParameterName("on", true);
  fScoringTransverseCmd->SetDefaultValue(true);
  fScoringTransverseCmd->AvailableForStates(G4State_Idle, G4State_PreInit);

  fScoringNeutralsCmd =
    new G4UIcmdWithABool("/sipm/scoring/countNeutrals", this);
  fScoringNeutralsCmd->SetGuidance(
    "Also tally neutral particles (e.g. shower photons) crossing the plane.");
  fScoringNeutralsCmd->SetParameterName("on", true);
  fScoringNeutralsCmd->SetDefaultValue(false);
  fScoringNeutralsCmd->AvailableForStates(G4State_Idle, G4State_PreInit);
}

SipmBarDetectorMessenger::~SipmBarDetectorMessenger()
{
  delete fNumPlanesCmd;
  delete fNumRingsCmd;
  delete fPlaneSpacingCmd;
  delete fHexThicknessCmd;
  delete fHexSideCmd;
  delete fHexFlatToFlatCmd;
  delete fPlaneTypeCmd;
  delete fSipmEnableCmd;
  delete fSideFinishCmd;
  delete fSideReflCmd;
  delete fFaceReflCmd;
  delete fSocketEnableCmd;
  delete fSocketDepthCmd;
  delete fSocketSipmThickCmd;
  delete fSocketGlueThickCmd;
  delete fSocketSizeXCmd;
  delete fSocketSizeYCmd;
  delete fSocketActiveXCmd;
  delete fSocketActiveYCmd;
  delete fStripActiveXCmd;
  delete fStripActiveYCmd;
  delete fSideContactGapCmd;
  delete fSocketDirectory;
  delete fMapEnableCmd;
  delete fMapBinSizeCmd;
  delete fMapSkinCmd;
  delete fMapWindowCmd;
  delete fMapRepeatsCmd;
  delete fMapPdeCmd;
  delete fMapRecordPosCmd;
  delete fMapPrescaleCmd;
  delete fMapDirectory;
  delete fTungstenEnableCmd;
  delete fTungstenThicknessCmd;
  delete fTungstenGapCmd;
  delete fTungstenMarginCmd;
  delete fTungstenX0Cmd;
  delete fScoringEnableCmd;
  delete fScoringMultiplicityCmd;
  delete fScoringTransverseCmd;
  delete fScoringNeutralsCmd;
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
  else if (command == fHexSideCmd)
    fDetector->SetHexSide(fHexSideCmd->GetNewDoubleValue(value));
  else if (command == fHexFlatToFlatCmd)
    fDetector->SetHexFlatToFlat(fHexFlatToFlatCmd->GetNewDoubleValue(value));
  else if (command == fPlaneTypeCmd) {
    G4int idx;
    G4String type;
    std::istringstream is(value);
    is >> idx >> type;
    fDetector->SetPlaneType(idx, type);
  }
  else if (command == fSipmEnableCmd)
    fDetector->SetSipmEnabled(fSipmEnableCmd->GetNewBoolValue(value));
  else if (command == fSideFinishCmd)
    fDetector->SetSideFinish(value);
  else if (command == fSideReflCmd)
    fDetector->SetSideReflectivity(fSideReflCmd->GetNewDoubleValue(value));
  else if (command == fFaceReflCmd)
    fDetector->SetFaceReflectivity(fFaceReflCmd->GetNewDoubleValue(value));
  else if (command == fSocketEnableCmd)
    fDetector->SetSocketEnabled(fSocketEnableCmd->GetNewBoolValue(value));
  else if (command == fSocketDepthCmd)
    fDetector->SetSocketDepth(fSocketDepthCmd->GetNewDoubleValue(value));
  else if (command == fSocketSipmThickCmd)
    fDetector->SetSocketSipmThickness(
        fSocketSipmThickCmd->GetNewDoubleValue(value));
  else if (command == fSocketGlueThickCmd)
    fDetector->SetSocketGlueThickness(
        fSocketGlueThickCmd->GetNewDoubleValue(value));
  else if (command == fSocketSizeXCmd)
    fDetector->SetSocketSipmSizeX(fSocketSizeXCmd->GetNewDoubleValue(value));
  else if (command == fSocketSizeYCmd)
    fDetector->SetSocketSipmSizeY(fSocketSizeYCmd->GetNewDoubleValue(value));
  else if (command == fSocketActiveXCmd)
    fDetector->SetSocketActiveSizeX(fSocketActiveXCmd->GetNewDoubleValue(value));
  else if (command == fSocketActiveYCmd)
    fDetector->SetSocketActiveSizeY(fSocketActiveYCmd->GetNewDoubleValue(value));
  else if (command == fStripActiveXCmd)
    fDetector->SetStripActiveSizeX(fStripActiveXCmd->GetNewDoubleValue(value));
  else if (command == fStripActiveYCmd)
    fDetector->SetStripActiveSizeY(fStripActiveYCmd->GetNewDoubleValue(value));
  else if (command == fSideContactGapCmd)
    fDetector->SetSideContactGap(fSideContactGapCmd->GetNewDoubleValue(value));
  else if (command == fMapEnableCmd)
    fDetector->SetMapEnabled(fMapEnableCmd->GetNewBoolValue(value));
  else if (command == fMapBinSizeCmd)
    fDetector->SetMapBinSize(fMapBinSizeCmd->GetNewDoubleValue(value));
  else if (command == fMapSkinCmd)
    fDetector->SetMapSkinThickness(fMapSkinCmd->GetNewDoubleValue(value));
  else if (command == fMapWindowCmd)
    fDetector->SetMapTimeWindow(fMapWindowCmd->GetNewDoubleValue(value));
  else if (command == fMapRepeatsCmd)
    fDetector->SetMapCountRepeats(fMapRepeatsCmd->GetNewBoolValue(value));
  else if (command == fMapPdeCmd)
    fDetector->SetMapApplyPDE(fMapPdeCmd->GetNewBoolValue(value));
  else if (command == fMapRecordPosCmd)
    fDetector->SetMapRecordPositions(fMapRecordPosCmd->GetNewBoolValue(value));
  else if (command == fMapPrescaleCmd)
    fDetector->SetMapPositionPrescale(fMapPrescaleCmd->GetNewIntValue(value));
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
  else if (command == fScoringEnableCmd)
    fDetector->SetScoringEnabled(fScoringEnableCmd->GetNewBoolValue(value));
  else if (command == fScoringMultiplicityCmd)
    fDetector->SetScoringCountMultiplicity(
        fScoringMultiplicityCmd->GetNewBoolValue(value));
  else if (command == fScoringTransverseCmd)
    fDetector->SetScoringCountTransverse(
        fScoringTransverseCmd->GetNewBoolValue(value));
  else if (command == fScoringNeutralsCmd)
    fDetector->SetScoringCountNeutrals(
        fScoringNeutralsCmd->GetNewBoolValue(value));
}