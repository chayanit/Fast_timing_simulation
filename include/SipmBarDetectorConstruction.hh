#pragma once

#include <array>
#include <globals.hh>
#include <G4LogicalVolume.hh>
#include <G4SystemOfUnits.hh>
#include <G4ThreeVector.hh>
#include <G4VUserDetectorConstruction.hh>
#include <vector>

class G4Material;
class G4OpticalSurface;
class G4VPhysicalVolume;
class SipmBarDetectorMessenger;
class SipmBarOpticsMessenger;

// Builds the detector: a honeycomb of hexagonal EJ-200/EJ-204 tiles with
// SiPMs, side wraps, top/bottom reflectors and an optional tungsten
// converter. All parameters are set by macro commands before /run/initialize.
class SipmBarDetectorConstruction : public G4VUserDetectorConstruction
{
public:
  enum ScintType { kEJ200 = 0, kEJ204 = 1 };

  SipmBarDetectorConstruction();
  ~SipmBarDetectorConstruction() override;
  G4VPhysicalVolume* Construct() override;
  void ConstructSDandField() override;

  void SetNumPlanes(G4int n);
  void SetNumRings(G4int r);
  void SetPlaneSpacing(G4double s);
  void SetHexThickness(G4double t);
  void SetPlaneType(G4int planeIdx, const G4String& type);

  // ---- SiPM array on/off ------------------------------------------------
  // Off also removes the sensor slot from the top mirror (bare, uncut tile).
  void   SetSipmEnabled(G4bool e);
  G4bool GetSipmEnabled() const { return fSipmEnabled; }

  // ---- Single-SiPM socket (off by default) -------------------------------
  // Replaces the 8-SiPM strip by one SiPM glued into a pocket at the centre
  // of the +z face. Only photons entering the SiPM's bottom face inside the
  // centred active area are detected. Needs the SiPMs enabled.
  void SetSocketEnabled(G4bool e);
  void SetSocketDepth(G4double d)         { fSocketDepth = d; }
  void SetSocketSipmThickness(G4double t) { fSocketSipmThickness = t; }
  void SetSocketGlueThickness(G4double t) { fSocketGlueThickness = t; }
  void SetSocketSipmSizeX(G4double s)     { fSocketSizeX = s; }
  void SetSocketSipmSizeY(G4double s)     { fSocketSizeY = s; }
  void SetSocketActiveSizeX(G4double s)   { fSocketActiveX = s; }
  void SetSocketActiveSizeY(G4double s)   { fSocketActiveY = s; }

  G4bool   GetSocketEnabled()       const { return fSocketEnabled; }
  // True when the socket geometry is actually built (needs the SiPMs on).
  G4bool   IsSocketActive()         const { return fSocketEnabled && fSipmEnabled; }
  G4double GetSocketDepth()         const { return fSocketDepth; }
  G4double GetSocketSipmThickness() const { return fSocketSipmThickness; }
  G4double GetSocketGlueThickness() const { return fSocketGlueThickness; }
  G4double GetSocketSipmSizeX()     const { return fSocketSizeX; }
  G4double GetSocketSipmSizeY()     const { return fSocketSizeY; }
  G4double GetSocketActiveSizeX()   const { return fSocketActiveX; }
  G4double GetSocketActiveSizeY()   const { return fSocketActiveY; }

  // ---- Active area of the 8-SiPM strip (no socket) ----------------------
  // 0 = the whole package counts through any face. If set, only photons
  // entering the bottom face inside the centred active area count.
  void SetStripActiveSizeX(G4double s)    { fStripActiveX = s; }
  void SetStripActiveSizeY(G4double s)    { fStripActiveY = s; }
  G4bool IsStripActiveAreaSet() const
    { return fStripActiveX > 0. || fStripActiveY > 0.; }

  // Number of SiPMs per tile: 8 (strip) or 1 (socket).
  G4int GetSipmsPerCell() const;

  // ---- Photon arrival map of the +z tile face ---------------------------
  // Enabling it splits a thin sensitive "skin" off the top of each tile.
  void SetMapEnabled(G4bool e)            { fMapEnabled = e; }
  void SetMapBinSize(G4double b);
  void SetMapSkinThickness(G4double t)    { fMapSkinThickness = t; }
  void SetMapTimeWindow(G4double w)       { fMapTimeWindow = w; }
  void SetMapCountRepeats(G4bool e)       { fMapCountRepeats = e; }
  void SetMapApplyPDE(G4bool e)           { fMapApplyPDE = e; }
  void SetMapRecordPositions(G4bool e)    { fMapRecordPositions = e; }
  void SetMapPositionPrescale(G4int k)    { if (k > 0) fMapPositionPrescale = k; }

  G4bool   GetMapEnabled()        const { return fMapEnabled; }
  G4double GetMapBinSize()        const { return fMapBinSize; }
  G4double GetMapSkinThickness()  const { return fMapSkinThickness; }
  G4double GetMapTimeWindow()     const { return fMapTimeWindow; }
  G4bool   GetMapCountRepeats()   const { return fMapCountRepeats; }
  G4bool   GetMapApplyPDE()       const { return fMapApplyPDE; }
  G4bool   GetMapRecordPositions()  const { return fMapRecordPositions; }
  G4int    GetMapPositionPrescale() const { return fMapPositionPrescale; }

  G4int    GetMapNBinsX()    const { return fMapNBinsX; }
  G4int    GetMapNBinsY()    const { return fMapNBinsY; }
  G4int    GetMapNBins()     const { return fMapNBinsX * fMapNBinsY; }
  G4double GetMapHalfSpanX() const { return 0.5 * fMapNBinsX * fMapBinSize; }
  G4double GetMapHalfSpanY() const { return 0.5 * fMapNBinsY * fMapBinSize; }
  G4int    GetMapTileCount() const { return fCellsPerPlane * fNumPlanes; }

  // Row-major map bin of a point in tile-local coordinates, -1 if outside.
  G4int MapBinIndex(G4double localX, G4double localY) const;

  // ---- Hexagon size -----------------------------------------------------
  // Regular hexagon, vertices along +-x. side = centre-to-vertex (default
  // 15 mm); flat-to-flat = sqrt(3)*side = 2*apothem, along y.
  void     SetHexSide(G4double s);
  void     SetHexFlatToFlat(G4double f);
  G4double GetHexSide()    const { return fHexSide; }
  G4double GetHexApothem() const;

  // ---- Side (edge) reflector ---------------------------------------------
  //   teflon    : PTFE behind a 10 um air gap (Fresnel + Lambertian, or
  //               purely Lambertian with /sipm/optics/teflonModel)
  //   paint     : Lambertian white paint in optical contact (no air gap)
  //   sheet     : specular reflector, constant R, behind the air gap
  //   esr       : 3M ESR behind the air gap, R(lambda), 395 nm cut-off
  //   aluminium : aluminium behind the air gap, R(angle, lambda)
  // sideReflectivity = hemispherical reflectance (teflon, paint, sheet).
  enum SideFinish { kSideTeflon = 0, kSidePaint = 1, kSideSheet = 2,
                    kSideEsr = 3, kSideAluminium = 4 };
  void       SetSideFinish(const G4String& f);
  void       SetSideReflectivity(G4double r) { fSideReflectivity = r; }
  void       SetFaceReflectivity(G4double r) { fFaceReflectivity = r; }
  SideFinish GetSideFinish()       const { return fSideFinish; }
  G4double   GetSideReflectivity() const { return fSideReflectivity; }
  G4double   GetFaceReflectivity() const { return fFaceReflectivity; }
  static G4String SideFinishName(SideFinish f);

  // ---- Top/bottom face reflector ---------------------------------------
  //   flat (default) : specular, constant R = faceReflectivity
  //   esr            : 3M ESR, R(lambda), specular (faceReflectivity unused)
  //   aluminium      : aluminium, complex index (faceReflectivity unused)
  //   teflon         : PTFE sheet, same model as the side teflon, with
  //                    faceReflectivity as its hemispherical reflectance
  enum FaceReflector { kFaceFlat = 0, kFaceEsr = 1, kFaceAluminium = 2,
                       kFaceTeflon = 3 };
  void SetFaceReflector(const G4String& f);
  FaceReflector GetFaceReflector() const { return fFaceReflector; }
  static G4String FaceReflectorName(FaceReflector f);

  // ---- Reflector model parameters (/sipm/optics/...) -------------------
  void SetTeflonFresnel(G4bool b)       { fTeflonFresnel = b; }
  void SetTeflonIndex(G4double n)       { fTeflonIndex = n; }
  void SetTeflonRoughness(G4double a)   { fTeflonRoughness = a; }
  void SetEsrReflectivity(G4double r)   { fEsrReflectivity = r; }
  void SetEsrCutoff(G4double l)         { fEsrCutoff = l; }
  void SetPdeWindowCorrection(G4bool b) { fPdeWindowCorr = b; }

  // ---- Air gap between tile faces and top/bottom mirrors ----------------
  // 0 = mirror in optical contact (no total internal reflection).
  // > 0 = TIR/Fresnel at the plastic first; escaping photons hit the mirror.
  void     SetFaceGap(G4double g) { fFaceGap = (g > 0.) ? g : 0.; }

  // ---- Near-contact side wrap ---------------------------------------------
  // 0 = wrap behind a 10 um air volume (perfect TIR). > 0 = air film of this
  // thickness; light can tunnel through it (frustrated TIR). Not for paint.
  void     SetSideContactGap(G4double g) { fSideContactGap = (g > 0.) ? g : 0.; }
  G4double GetSideContactGap() const     { return fSideContactGap; }
  G4double GetFaceGap() const     { return fFaceGap; }

  // ---- Scintillator optics (/sipm/optics/...) ----------------------------
  // One parameter set per plastic. riseTime is tau_r of the bi-exponential
  //     f(t) = (exp(-t/tau_d) - exp(-t/tau_r)) / (tau_d - tau_r);
  // it is converted to Geant4's convention with G4RiseTime().
  struct ScintOptics {
    G4double yield;       // photons per MeV (electron-equivalent)
    G4double riseTime;    // bi-exponential tau_r [Geant4 units]
    G4double decayTime;   // tau_d
    G4double birks;       // Birks constant kB [length/energy]
    G4double absLength;   // bulk attenuation length (datasheet)
    G4double wlsAbs372;   // self-absorption length at 372 nm (measured)
  };
  ScintOptics&       Optics(ScintType t)       { return t == kEJ204 ? fOptEJ204 : fOptEJ200; }
  const ScintOptics& Optics(ScintType t) const { return t == kEJ204 ? fOptEJ204 : fOptEJ200; }

  void SetDispersion(G4bool b)        { fDispersion = b; }
  void SetSelfAbsorption(G4bool b)    { fSelfAbsorption = b; }
  void SetWlsQuantumYield(G4double q) { fWlsQY = q; }
  void SetWlsEdgeWidth(G4double w)    { fWlsEdgeWidth = w; }
  void SetFaceRoughness(G4double a)   { fFaceRoughness = a; }
  void SetPdeScale(G4double s)        { fPdeScale = s; }
  void SetGlueRIndex(G4double n)      { fGlueRIndex = n; }
  void SetSipmWindowRIndex(G4double n){ fSipmWindowRIndex = n; }
  // Birks off: no quenching. Decay off: photons are emitted at the moment of
  // the energy deposit (no rise and no decay time).
  void SetBirksEnabled(G4bool b)      { fBirksEnabled = b; }
  void SetDecayEnabled(G4bool b)      { fDecayEnabled = b; }
  // Emission-time model. "biexp": Geant4 G4Scintillation rise/decay (the
  // riseTime/decayTime above). "cascade4": Geant4 emits every scintillation
  // photon with no delay and the SiPM SD adds the sum of four exponential
  // delays (P. Gorbounov, Note 1, 02.12.2026). Both need decayEnable true.
  void SetCascadeEmission(G4bool b)   { fCascadeEmission = b; }
  void SetCascadeTaus(const std::array<G4double, 4>& t) { fCascadeTau = t; }
  // Gaussian single-photon time resolution (sigma) added to every detected
  // photon; 0 = off.
  void SetSptrSigma(G4double s)       { fSptrSigma = s; }
  G4bool GetCascadeEmission() const   { return fCascadeEmission; }
  const std::array<G4double, 4>& GetCascadeTaus() const { return fCascadeTau; }
  G4double GetSptrSigma() const       { return fSptrSigma; }

  G4bool   GetDispersion()       const { return fDispersion; }
  G4bool   GetSelfAbsorption()   const { return fSelfAbsorption; }
  G4double GetFaceRoughness()    const { return fFaceRoughness; }
  G4double GetPdeScale()         const { return fPdeScale; }

  // Geant4's SCINTILLATIONRISETIME for a bi-exponential tau_r:
  // t1 = tau_r*tau_d/(tau_d - tau_r).
  static G4double G4RiseTime(G4double tauR, G4double tauD);

  // ---- Tungsten converter in front of the first plane ------------------
  void SetTungstenEnabled(G4bool e)            { fTungstenEnabled = e; }
  void SetTungstenThicknessX0(G4double t)      { fTungstenThicknessX0 = t; }
  void SetTungstenGap(G4double g)              { fTungstenGap = g; }
  void SetTungstenMargin(G4double m)           { fTungstenMargin = m; }
  void SetTungstenRadiationLength(G4double x)  { fTungstenX0 = x; }

  G4double GetScintHalfLengthZ() const { return fHexThickness / 2.; }
  G4double GetScintHalfLengthX() const { return fHoneycombExtent; }
  G4double GetScintHalfLengthY() const { return fHoneycombExtent; }
  G4double GetFirstPlaneZ()      const { return 0.; }
  G4int    GetSipmCount()        const { return fTotalSipms; }
  G4int    GetNumPlanes()        const { return fNumPlanes; }
  G4int    GetNumRings()         const { return fNumRings; }
  G4int    GetCellsPerPlane()    const { return fCellsPerPlane; }
  G4double GetPlaneSpacing()     const { return fPlaneSpacing; }

  // ---- Tungsten converter accessors --------------------------------------
  G4bool   GetTungstenEnabled()        const { return fTungstenEnabled; }
  G4double GetTungstenThicknessX0()    const { return fTungstenThicknessX0; }
  G4double GetTungstenRadiationLength() const { return fTungstenX0; }
  // Physical thickness in mm
  G4double GetTungstenThicknessMM()    const
    { return fTungstenEnabled ? fTungstenThicknessX0 * fTungstenX0 : 0.; }
  G4double GetTungstenGap()            const { return fTungstenGap; }

  // ---- Scoring plane behind the tungsten --------------------------------
  // Counts tracks crossing a thin plane behind the tungsten (built only with
  // tungsten). These flags can also be changed after /run/initialize.
  void   SetScoringEnabled(G4bool e)           { fScoringEnabled = e; }
  void   SetScoringCountMultiplicity(G4bool e) { fScoringCountMultiplicity = e; }
  void   SetScoringCountTransverse(G4bool e)   { fScoringCountTransverse = e; }
  void   SetScoringCountNeutrals(G4bool e)     { fScoringCountNeutrals = e; }

  G4bool GetScoringEnabled()           const { return fScoringEnabled; }
  G4bool GetScoringCountMultiplicity() const { return fScoringCountMultiplicity; }
  G4bool GetScoringCountTransverse()   const { return fScoringCountTransverse; }
  G4bool GetScoringCountNeutrals()     const { return fScoringCountNeutrals; }

  // z of the upstream face of the first plane (incl. gap and mirror).
  G4double GetAssemblyFrontZ() const
    { return GetFirstPlaneZ() - GetScintHalfLengthZ() - fFaceGap
             - fMirrorThickness; }

  // Most upstream face (tungsten if enabled); the beam starts 1 mm before it.
  G4double GetUpstreamFaceZ() const
    { return fTungstenEnabled
           ? GetAssemblyFrontZ() - fTungstenGap - GetTungstenThicknessMM()
           : GetAssemblyFrontZ(); }

  const std::vector<G4ThreeVector>& GetSipmPositions() const
    { return fSipmPositions; }

  // Cell-centre positions in the x-y plane.
  const std::vector<G4ThreeVector>& GetCellOffsets() const
    { return fCellOffsets; }

  // Number of cells in a honeycomb with this many rings.
  static G4int CellCount(G4int rings);

private:
  // Materials (EJ-200, EJ-204, air, SiPM, glue, tungsten).
  void DefineMaterials();
  // Optical tables, Birks constants and the tile-face surface, from the
  // current /sipm/optics settings (called in Construct()).
  void BuildOpticalProperties();
  // Optical surfaces of the SiPMs, wraps and mirrors.
  void AssignSurfaceProperties();
  // Applies the chosen side/face reflector settings to the surfaces.
  void ConfigureReflectors();
  // World volume (air).
  void BuildWorld();
  // Hexagonal tile; pocketHalf != nullptr cuts the SiPM socket pocket
  // (half-lengths) at pocketPos in the tile frame.
  G4LogicalVolume* MakeScintillatorLV(const G4String& name,
                                      G4Material* scintMat,
                                      G4double thickness,
                                      const G4ThreeVector* pocketHalf = nullptr,
                                      const G4ThreeVector& pocketPos = G4ThreeVector());
  // Number of photon-map bins for the current tile size.
  void RecomputeMapBinning();
  // Cell-centre and SiPM positions of the honeycomb.
  void ComputeHoneycombOffsets();
  // Places tiles, SiPMs, wraps and mirrors of every plane.
  void BuildPlanes();
  // Tungsten plate in front of the first plane.
  void BuildTungsten();
  // Scoring plane right behind the tungsten.
  void BuildScoringPlane(G4double tungstenBackZ);

  SipmBarDetectorMessenger* fMessenger = nullptr;
  SipmBarOpticsMessenger*   fOpticsMessenger = nullptr;
  G4OpticalSurface*         fFaceSurface = nullptr;   // rough tile face -> air

  G4int    fNumPlanes    = 3;
  G4int    fNumRings     = 1;
  G4double fPlaneSpacing = 50.0;
  G4double fHexThickness = 10.0;
  G4double fHexSide      = 15.0;   // mm, centre-to-vertex (= side length)
  std::vector<ScintType> fPlaneTypes;

  G4double fMirrorThickness = 0.1;   // mm (mm == 1 internally)

  // ---- Side (edge) reflector and top/bottom mirrors ---------------------
  SideFinish fSideFinish       = kSideTeflon;
  // PTFE measured 92.5-94.5 % at 450 nm (arXiv:2007.06626).
  G4double   fSideReflectivity = 0.95;
  G4double   fFaceReflectivity = 0.80;
  G4double   fFaceGap          = 0.;     // mirror in contact
  FaceReflector fFaceReflector = kFaceFlat;
  // PTFE: Fresnel part on top of the diffuse reflection (n 1.35); facet
  // width assumed.
  G4bool     fTeflonFresnel   = true;
  G4double   fTeflonIndex     = 1.35;
  G4double   fTeflonRoughness = 10.*CLHEP::deg;
  // 3M ESR in air: >= 98 % (datasheet), 0.98-0.99 measured; cut-off 395 nm.
  G4double   fEsrReflectivity = 0.985;
  G4double   fEsrCutoff       = 395.*CLHEP::nm;
  // Divide the window Fresnel loss out of the datasheet PDE (Geant4
  // simulates that boundary itself).
  G4bool     fPdeWindowCorr   = true;

  // ---- Scintillator optics defaults ---------------------------------------
  // Eljen datasheet: yield, rise, decay, attenuation. Birks kB 0.143 mm/MeV
  // (NIM A 797 (2015) 94). Self-absorption at 372 nm: arXiv:2608.13710.
  ScintOptics fOptEJ200{10000./CLHEP::MeV, 0.9*CLHEP::ns, 2.1*CLHEP::ns,
                        0.143*CLHEP::mm/CLHEP::MeV, 380.*CLHEP::cm,
                        28.2*CLHEP::mm};
  ScintOptics fOptEJ204{10400./CLHEP::MeV, 0.7*CLHEP::ns, 1.8*CLHEP::ns,
                        0.143*CLHEP::mm/CLHEP::MeV, 160.*CLHEP::cm,
                        26.6*CLHEP::mm};
  G4bool   fDispersion      = true;              // measured n(lambda)
  G4bool   fSelfAbsorption  = true;              // G4OpWLS absorption edge
  G4bool   fBirksEnabled    = true;              // /sipm/optics/birksEnable
  G4bool   fDecayEnabled    = true;              // /sipm/optics/decayEnable
  G4bool   fCascadeEmission = false;             // /sipm/optics/emissionModel
  // matrix, transfer 1, transfer 2, emission: EJ-204 best fit of
  // P. Gorbounov (email 17.11.2026; Note 1 prints 727 ps, but 797 ps gives
  // the 0.70 ns 10-90% rise and 2.20 ns FWHM; decay ~0.95 ns).
  std::array<G4double, 4> fCascadeTau{10.*CLHEP::ps, 339.*CLHEP::ps,
                                      823.*CLHEP::ps, 797.*CLHEP::ps};
  G4double fSptrSigma       = 0.;                // /sipm/optics/sptrSigma
  G4double fWlsQY           = 0.9;               // re-emission probability
  G4double fWlsEdgeWidth    = 10.*CLHEP::nm;     // ASSUMED edge e-folding
  // Microfacet sigma_alpha of tile faces facing air (arXiv:2407.10741);
  // 0 = perfectly smooth.
  G4double fFaceRoughness   = 3.45*CLHEP::deg;
  G4double fPdeScale        = 1.0;               // x the PDE table (peak 0.40)
  G4double fGlueRIndex      = 1.57;              // Eljen EJ-500 optical cement
  G4double fSipmWindowRIndex= 1.57;              // HPK S14160 silicone window

  // ---- SiPM array --------------------------------------------------------
  G4bool fSipmEnabled = true;

  // ---- Single-SiPM socket ------------------------------------------------
  G4bool   fSocketEnabled       = false;
  G4double fSocketDepth         = 1.30;  // mm, pocket depth into the +z face
  G4double fSocketSipmThickness = 1.35;  // mm, SiPM package thickness
  G4double fSocketGlueThickness = 0.05;  // mm, glue film at the pocket floor
  G4double fSocketSizeX         = 4.2;   // mm, SiPM package (= pocket) size in x
  G4double fSocketSizeY         = 3.0;   // mm, SiPM package (= pocket) size in y
  G4double fSocketActiveX       = 3.0;   // mm, effective photosensitive area, x
  G4double fSocketActiveY       = 3.0;   // mm, effective photosensitive area, y

  // Strip mode (no socket): 0 = whole package counts.
  G4double fStripActiveX        = 0.;    // mm
  G4double fStripActiveY        = 0.;    // mm

  // ---- Photon arrival map ------------------------------------------------
  G4bool   fMapEnabled       = false;
  G4double fMapBinSize       = 3.0;    // mm
  G4double fMapSkinThickness = 0.1;    // mm carved off the tile's +z face
  G4double fMapTimeWindow    = 1.0;    // ns after the primary enters the tile
  G4bool   fMapCountRepeats  = false;  // count every arrival, not just first
  G4bool   fMapApplyPDE      = false;  // weight arrivals by the SiPM PDE
  G4bool   fMapRecordPositions  = false;  // keep raw (x,y,t) per arrival
  G4int    fMapPositionPrescale = 1000;   // keep 1 arrival in this many
  G4int    fMapNBinsX        = 10;
  G4int    fMapNBinsY        = 10;

  // ---- Tungsten converter parameters -------------------------------------
  G4bool   fTungstenEnabled     = false;
  G4double fTungstenThicknessX0 = 1.0;    // thickness in radiation lengths
  G4double fTungstenX0          = 3.5;    // mm per X0 for tungsten (~3.5 mm)
  G4double fTungstenGap         = 2.0;    // mm, plate back face -> cell front
  G4double fTungstenMargin      = 10.0;   // mm, transverse margin beyond honeycomb

  // ---- Scoring-plane parameters (see BuildScoringPlane()) ---------------
  G4bool fScoringEnabled           = true;
  G4bool fScoringCountMultiplicity = true;
  G4bool fScoringCountTransverse   = true;
  G4bool fScoringCountNeutrals     = false;

  G4int    fCellsPerPlane   = 7;
  G4int    fTotalSipms      = 168;
  G4double fHoneycombExtent = 0.;
  std::vector<G4ThreeVector> fCellOffsets;
  std::vector<G4ThreeVector> fSipmPositions;

  G4Material* fWorldMat = nullptr;
  G4Material* fEJ200    = nullptr;
  G4Material* fEJ204    = nullptr;
  G4Material* fSipmMat  = nullptr;
  G4Material* fTungstenMat = nullptr;
  G4Material* fGlueMat     = nullptr;   // optical glue, RINDEX 1.58 (socket mode)

  G4LogicalVolume* fWorldLV       = nullptr;
  G4LogicalVolume* fSipmLV        = nullptr;
  G4LogicalVolume* fScintLV_EJ200 = nullptr;
  G4LogicalVolume* fScintLV_EJ204 = nullptr;
  G4LogicalVolume* fSkinLV_EJ200  = nullptr;
  G4LogicalVolume* fSkinLV_EJ204  = nullptr;
  G4LogicalVolume* fTungstenLV    = nullptr;
  G4LogicalVolume* fScoringPlaneLV = nullptr;

  G4VPhysicalVolume* fWorldPV         = nullptr;
  G4VPhysicalVolume* fTungstenPV      = nullptr;
  G4VPhysicalVolume* fScoringPlanePV  = nullptr;
  G4VPhysicalVolume* fMirrorPV_EJ200  = nullptr;
  G4VPhysicalVolume* fMirrorPV_EJ204  = nullptr;
  std::vector<G4VPhysicalVolume*> fScintPVs;
  std::vector<G4VPhysicalVolume*> fSipmPVs;

  G4OpticalSurface* fScintToSipmSurface = nullptr;
  G4OpticalSurface* fTeflonSurface      = nullptr;
  G4OpticalSurface* fTopMirrorSurface   = nullptr;
  // sideFinish paint: diffuse reflection directly at the plastic face.
  G4OpticalSurface* fPaintSurface       = nullptr;

  // Near-contact side wrap (fSideContactGap > 0)
  G4double          fSideContactGap      = 0.;               // air film; 0 = off
  G4double          fContactLayerT       = 1.0e-3;           // mm = 1 um
  G4Material*       fIndexMatchMat200    = nullptr;          // layer behind the film,
  G4Material*       fIndexMatchMat204    = nullptr;          // RINDEX identical to its plastic
  G4OpticalSurface* fContactFilmSurface  = nullptr;          // coated: the air film
  G4OpticalSurface* fContactEndMirror    = nullptr;          // closes the layer ends
};