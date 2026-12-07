#include "SipmBarDetectorConstruction.hh"
#include "SipmBarDetectorMessenger.hh"
#include "SipmBarOpticsMessenger.hh"
#include "SipmBarSiPMSD.hh"
#include "SipmBarScoringPlaneSD.hh"
#include "SipmBarPhotonMapSD.hh"
#include "SipmPde.hh"
#include "SipmReflectors.hh"
#include "SipmFilmBoundary.hh"

#include <G4SubtractionSolid.hh>
#include <G4VSolid.hh>
#include <G4Exception.hh>
#include <G4IonisParamMat.hh>

#include <G4Box.hh>
#include <G4Cons.hh>
#include <G4Polyhedra.hh>
#include <G4Colour.hh>
#include <G4LogicalBorderSurface.hh>
#include <G4LogicalSkinSurface.hh>
#include <G4LogicalVolume.hh>
#include <G4Material.hh>
#include <G4MaterialPropertiesTable.hh>
#include <G4NistManager.hh>
#include <G4OpticalParameters.hh>
#include <G4OpticalSurface.hh>
#include <G4PVPlacement.hh>
#include <G4SDManager.hh>
#include <G4PhysicalConstants.hh>
#include <G4SystemOfUnits.hh>
#include <G4VisAttributes.hh>

#include <array>
#include <sstream>
#include <cmath>
#include <string>
#include <algorithm>
#include <utility>
#include <vector>

namespace
{
// Side wrap (behind a thin air gap) and 8-SiPM strip dimensions.
constexpr G4double kTeflonAirGap      = 10.0 * CLHEP::um;
constexpr G4double kTeflonWrap        = 0.5  * CLHEP::mm;
constexpr G4double kSipmSide_x        = 4.2  * CLHEP::mm;
constexpr G4double kSipmSide_y        = 3.0  * CLHEP::mm;
constexpr G4double kSipmThickness     = 0.5  * CLHEP::mm;
constexpr G4int    kSipmsPerCell      = 8;
constexpr G4double kSipmGap           = 0.0 * CLHEP::mm;

// Points of the placeholder surface tables in AssignSurfaceProperties().
constexpr G4int kNOpt = 5;

}  // namespace

// --------------------------------------------------------------------
//  Optical data for EJ-200 / EJ-204 (used by BuildOpticalProperties)
// --------------------------------------------------------------------
namespace SipmOptics
{
// lambda[nm] = kHc / E
constexpr G4double kHc = 1239.84193 * CLHEP::eV;

// Common photon-energy grid for every optical table: 300-700 nm in 2 nm
// steps, returned in increasing energy (Geant4 requires that order).
inline std::vector<G4double> EnergyGrid()
{
  std::vector<G4double> e;
  for (G4int lam = 700; lam >= 300; lam -= 2) e.push_back(kHc / lam);
  return e;
}

// Emission spectra per unit wavelength (relative), Eljen datasheet curves
// digitised in SSLG4 (arXiv:2405.02500). "extrap." = tails added here.
constexpr std::array<std::pair<double,double>,65> kEmisEJ200{{
  {380.0,0.001},{382.0,0.001},{384.0,0.001},{386.1,0.001},{388.0,0.001},{390.1,0.001},
  {392.0,0.001},{394.0,0.001},{396.0,0.000},{397.9,0.002},{400.0,0.006},{401.9,0.016},
  {404.0,0.044},{406.0,0.101},{408.0,0.173},{410.1,0.251},{412.0,0.348},{414.0,0.454},
  {416.0,0.596},{417.9,0.728},{420.1,0.861},{422.1,0.949},{423.9,0.991},{426.0,0.999},
  {428.0,0.982},{430.0,0.956},{432.1,0.926},{434.0,0.890},{436.0,0.850},{438.0,0.804},
  {440.0,0.755},{442.1,0.706},{444.0,0.658},{446.0,0.617},{448.0,0.582},{449.9,0.549},
  {452.1,0.519},{454.0,0.492},{456.1,0.468},{458.1,0.448},{459.9,0.429},{462.0,0.410},
  {464.1,0.389},{466.0,0.364},{467.9,0.337},{470.1,0.306},{472.0,0.271},{474.0,0.238},
  {476.0,0.212},{478.0,0.191},{480.1,0.171},{481.9,0.153},{484.0,0.137},{486.1,0.123},
  {488.0,0.109},{489.9,0.098},{492.1,0.087},{494.0,0.077},{496.0,0.068},{498.0,0.059},
  {500.0,0.056},
  {510.0,0.030},{520.0,0.015},{530.0,0.006},{545.0,0.000}          // extrap.
}};
constexpr std::array<std::pair<double,double>,80> kEmisEJ204{{
  {365.0,0.000},{370.0,0.005},{375.0,0.020},                          // extrap.
  {380.0,0.041},{381.6,0.058},{383.2,0.085},{384.8,0.124},
  {386.4,0.176},{388.0,0.239},{389.6,0.316},{391.2,0.415},{392.8,0.519},{394.4,0.623},
  {396.0,0.709},{397.6,0.780},{399.2,0.843},{400.8,0.884},{402.4,0.925},{404.0,0.958},
  {405.6,0.980},{407.2,0.997},{408.8,1.000},{410.4,0.989},{412.0,0.961},{413.6,0.914},
  {415.2,0.832},{416.8,0.750},{418.4,0.678},{420.0,0.626},{421.6,0.590},{423.2,0.560},
  {424.8,0.538},{426.4,0.516},{428.0,0.500},{429.6,0.489},{431.2,0.475},{432.8,0.461},
  {434.4,0.445},{436.0,0.431},{437.6,0.418},{439.2,0.401},{440.8,0.382},{442.4,0.365},
  {444.0,0.349},{445.6,0.332},{447.2,0.310},{448.8,0.291},{450.4,0.269},{452.0,0.247},
  {453.6,0.223},{455.2,0.201},{456.8,0.181},{458.4,0.168},{460.0,0.151},{463.2,0.127},
  {464.8,0.116},{466.4,0.107},{468.0,0.096},{469.6,0.088},{471.2,0.083},{472.8,0.074},
  {474.4,0.069},{476.0,0.066},{477.6,0.061},{479.2,0.058},{480.8,0.055},{482.4,0.052},
  {484.0,0.047},{485.6,0.044},{487.2,0.041},{488.8,0.039},{490.4,0.036},{492.0,0.033},
  {493.6,0.030},{495.2,0.025},{496.8,0.025},{498.4,0.022},{500.0,0.020},
  {510.0,0.008},{520.0,0.000}                                         // extrap.
}};

// Linear interpolation in a (x, y) table; 0 outside its range.
template <std::size_t N>
inline double Interp(const std::array<std::pair<double,double>,N>& t, double x)
{
  if (x <= t.front().first || x >= t.back().first) return 0.;
  for (std::size_t i = 1; i < N; ++i)
    if (x <= t[i].first) {
      const double f = (x - t[i-1].first) / (t[i].first - t[i-1].first);
      return t[i-1].second + f * (t[i].second - t[i-1].second);
    }
  return 0.;
}

// Relative emission per nm of EJ-200 or EJ-204 at lamNm.
inline G4double EmissionPerNm(G4bool ej204, G4double lamNm)
{
  return ej204 ? Interp(kEmisEJ204, lamNm) : Interp(kEmisEJ200, lamNm);
}

// Refractive index n = A + B exp(-C lambda[nm]) measured on BC-408/BC-404
// (arXiv:2608.13710), valid 370-660 nm, held constant outside.
inline G4double RIndexPVT(G4bool ej204, G4double lamNm)
{
  const G4double l = std::clamp(lamNm, 370., 660.);
  return ej204 ? 1.578 + 0.818 * std::exp(-0.00729 * l)
               : 1.518 + 0.640 * std::exp(-0.00423 * l);
}
}  // namespace SipmOptics

// ----------------------------------------------------------------
// Centre-to-flat distance of the hexagon.
G4double SipmBarDetectorConstruction::GetHexApothem() const
{
  return fHexSide * std::sqrt(3.) / 2.;
}

// ----------------------------------------------------------------
G4int SipmBarDetectorConstruction::CellCount(G4int R)
{
  return 1 + 3 * R * (R + 1);
}

// ----------------------------------------------------------------
// Sets the defaults and creates the macro messengers.
SipmBarDetectorConstruction::SipmBarDetectorConstruction()
{
  fMessenger    = new SipmBarDetectorMessenger(this);
  fOpticsMessenger = new SipmBarOpticsMessenger(this);
  fNumPlanes    = 3;
  fNumRings     = 1;
  fPlaneSpacing = 50.0 * CLHEP::mm;
  fHexThickness = 10.0 * CLHEP::mm;
  fPlaneTypes   = {kEJ200, kEJ200, kEJ204};

  fMirrorThickness     = 0.1  * CLHEP::mm;
  fTungstenEnabled     = false;
  fTungstenThicknessX0 = 1.0;              // radiation lengths
  fTungstenX0          = 3.5  * CLHEP::mm; // W radiation length
  fTungstenGap         = 2.0  * CLHEP::mm;
  fTungstenMargin      = 10.0 * CLHEP::mm;

  fSipmEnabled       = true;
  fMapEnabled        = false;
  fMapBinSize        = 3.0 * CLHEP::mm;
  fMapSkinThickness  = 0.1 * CLHEP::mm;
  fMapTimeWindow     = 1.0 * CLHEP::ns;
  fMapCountRepeats   = false;
  fMapApplyPDE       = false;

  DefineMaterials();
  AssignSurfaceProperties();
  RecomputeMapBinning();
  ComputeHoneycombOffsets();
}

SipmBarDetectorConstruction::~SipmBarDetectorConstruction()
{
  delete fMessenger;
  delete fOpticsMessenger;
}

// ----------------------------------------------------------------------
//  Setters (called from SipmBarDetectorMessenger before /run/initialize)
// ----------------------------------------------------------------------
void SipmBarDetectorConstruction::SetNumPlanes(G4int n)
{
  fNumPlanes = n;
  fPlaneTypes.resize(n, kEJ200);
  ComputeHoneycombOffsets();
}

void SipmBarDetectorConstruction::SetNumRings(G4int r)
{
  fNumRings = r;
  ComputeHoneycombOffsets();
}

void SipmBarDetectorConstruction::SetSipmEnabled(G4bool e)
{
  fSipmEnabled = e;
  ComputeHoneycombOffsets();   // recomputes fTotalSipms
}

void SipmBarDetectorConstruction::SetSocketEnabled(G4bool e)
{
  fSocketEnabled = e;
  ComputeHoneycombOffsets();   // SiPMs per cell changes 8 <-> 1
}

G4int SipmBarDetectorConstruction::GetSipmsPerCell() const
{
  return IsSocketActive() ? 1 : kSipmsPerCell;
}

void SipmBarDetectorConstruction::SetMapBinSize(G4double b)
{
  if (b > 0.) { fMapBinSize = b; RecomputeMapBinning(); }
}

// ----------------------------------------------------------------
//  Photon-map grid: rectangular, centred on the tile, covering the
//  hexagon's bounding box, with an even number of bins per axis (no bin
//  straddles x = 0 or y = 0). Bins outside the hexagon stay empty.
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::RecomputeMapBinning()
{
  const auto nHalf = [this](G4double extent) {
    return std::max(1, (G4int)std::ceil(extent / fMapBinSize - 1.e-9));
  };
  fMapNBinsX = 2 * nHalf(fHexSide);
  fMapNBinsY = 2 * nHalf(GetHexApothem());
}

G4int SipmBarDetectorConstruction::MapBinIndex(G4double localX,
                                               G4double localY) const
{
  const G4double hx = GetMapHalfSpanX();
  const G4double hy = GetMapHalfSpanY();
  if (localX < -hx || localX >= hx || localY < -hy || localY >= hy) return -1;

  const G4int ix = (G4int)std::floor((localX + hx) / fMapBinSize);
  const G4int iy = (G4int)std::floor((localY + hy) / fMapBinSize);
  if (ix < 0 || ix >= fMapNBinsX || iy < 0 || iy >= fMapNBinsY) return -1;

  return iy * fMapNBinsX + ix;
}

void SipmBarDetectorConstruction::SetHexSide(G4double s)
{
  if (s <= 0.) return;
  fHexSide = s;
  RecomputeMapBinning();       // map grid spans the hexagon's bounding box
  ComputeHoneycombOffsets();   // cell pitch and honeycomb extent
}

void SipmBarDetectorConstruction::SetHexFlatToFlat(G4double f)
{
  SetHexSide(f / std::sqrt(3.));   // flat-to-flat = 2*apothem = sqrt(3)*side
}

void SipmBarDetectorConstruction::SetSideFinish(const G4String& f)
{
  G4String s = f;
  std::transform(s.begin(), s.end(), s.begin(), ::tolower);
  if      (s == "teflon")    fSideFinish = kSideTeflon;
  else if (s == "paint")     fSideFinish = kSidePaint;
  else if (s == "sheet")     fSideFinish = kSideSheet;
  else if (s == "esr")       fSideFinish = kSideEsr;
  else if (s == "aluminium" || s == "aluminum") fSideFinish = kSideAluminium;
  else {
    G4ExceptionDescription msg;
    msg << "/sipm/det/sideFinish: unknown value '" << f
        << "'. Use teflon, paint, sheet, esr or aluminium. Keeping "
        << SideFinishName(fSideFinish) << ".";
    G4Exception("SipmBarDetectorConstruction::SetSideFinish", "Side01",
                JustWarning, msg);
  }
}

G4String SipmBarDetectorConstruction::SideFinishName(SideFinish f)
{
  switch (f) {
    case kSidePaint:     return "paint";
    case kSideSheet:     return "sheet";
    case kSideEsr:       return "esr";
    case kSideAluminium: return "aluminium";
    default:             return "teflon";
  }
}

void SipmBarDetectorConstruction::SetFaceReflector(const G4String& f)
{
  G4String s = f;
  std::transform(s.begin(), s.end(), s.begin(), ::tolower);
  if      (s == "flat")   fFaceReflector = kFaceFlat;
  else if (s == "esr")    fFaceReflector = kFaceEsr;
  else if (s == "teflon") fFaceReflector = kFaceTeflon;
  else if (s == "aluminium" || s == "aluminum") fFaceReflector = kFaceAluminium;
  else {
    G4ExceptionDescription msg;
    msg << "/sipm/det/faceReflector: unknown value '" << f
        << "'. Use flat, esr, aluminium or teflon. Keeping "
        << FaceReflectorName(fFaceReflector) << ".";
    G4Exception("SipmBarDetectorConstruction::SetFaceReflector", "Face01",
                JustWarning, msg);
  }
}

G4String SipmBarDetectorConstruction::FaceReflectorName(FaceReflector f)
{
  switch (f) {
    case kFaceEsr:       return "esr";
    case kFaceAluminium: return "aluminium";
    case kFaceTeflon:    return "teflon";
    default:             return "flat";
  }
}

void SipmBarDetectorConstruction::SetPlaneSpacing(G4double s) { fPlaneSpacing = s; }
void SipmBarDetectorConstruction::SetHexThickness(G4double t) { fHexThickness = t; }

void SipmBarDetectorConstruction::SetPlaneType(G4int idx, const G4String& type)
{
  if (idx < 0) return;
  if (idx >= (G4int)fPlaneTypes.size()) {
    fPlaneTypes.resize(idx + 1, kEJ200);
  }
  fPlaneTypes[idx] = (type == "EJ204" || type == "ej204") ? kEJ204 : kEJ200;
}

// ----------------------------------------------------------------
//  Honeycomb offsets: ring-by-ring using axial hex coordinates
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::ComputeHoneycombOffsets()
{
  fCellOffsets.clear();

  // Centre-to-centre spacing (30.5 mm for the default 15 mm side), with a
  // floor that keeps the wraps of neighbouring cells from overlapping.
  const G4double dNominal = GetHexApothem() * std::sqrt(3.) + 8.0 * CLHEP::mm;
  const G4double dMin     = 2. * (GetHexApothem() + kTeflonAirGap + kTeflonWrap)
                          + 0.1 * CLHEP::mm;
  const G4double d        = std::max(dNominal, dMin);

  // Six neighbor directions at 30°, 90°, 150°, 210°, 270°, 330°
  const G4double ang[6] = {
    30.*CLHEP::deg,   90.*CLHEP::deg,   150.*CLHEP::deg,
    210.*CLHEP::deg,  270.*CLHEP::deg,  330.*CLHEP::deg
  };
  G4double dirX[6], dirY[6];
  for (G4int i = 0; i < 6; ++i) {
    dirX[i] = d * std::cos(ang[i]);
    dirY[i] = d * std::sin(ang[i]);
  }

  // Center cell
  fCellOffsets.push_back(G4ThreeVector(0., 0., 0.));

  // For each ring: start at ring × dir[4] (bottom, 270°),
  // then walk directions 0-5 with 'ring' steps each.
  for (G4int ring = 1; ring <= fNumRings; ++ring)
  {
    G4double cx = ring * dirX[4];
    G4double cy = ring * dirY[4];

    for (G4int side = 0; side < 6; ++side) {
      for (G4int step = 0; step < ring; ++step) {
        fCellOffsets.push_back(G4ThreeVector(cx, cy, 0.));
        cx += dirX[side];
        cy += dirY[side];
      }
    }
  }

  fCellsPerPlane = (G4int)fCellOffsets.size();
  fTotalSipms    = fSipmEnabled
                 ? fCellsPerPlane * fNumPlanes * GetSipmsPerCell()
                 : 0;

  G4double maxR = 0.;
  for (const auto& off : fCellOffsets) {
    G4double dist = std::sqrt(off.x()*off.x() + off.y()*off.y());
    if (dist > maxR) maxR = dist;
  }
  fHoneycombExtent = maxR + GetHexApothem();
}

// ----------------------------------------------------------------
//  Materials
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::DefineMaterials()
{
  // Optical properties are added later, in BuildOpticalProperties().
  auto* nist = G4NistManager::Instance();
  auto* elH  = nist->FindOrBuildElement("H");
  auto* elC  = nist->FindOrBuildElement("C");

  fWorldMat = nist->FindOrBuildMaterial("G4_AIR");

  // --------------------------------------------------------------
  //  EJ-200 and EJ-204 (polyvinyltoluene base, 1.023 g/cm3).
  //  Composition from the Eljen datasheet atom densities:
  //    EJ-200: 5.17e22 H/cm3, 4.69e22 C/cm3 -> H 8.47 %, C 91.53 % by mass
  //    EJ-204: 5.15e22 H/cm3, 4.68e22 C/cm3 -> H 8.45 %, C 91.55 % by mass
  //  Mean excitation energy 64.7 eV as G4_PLASTIC_SC_VINYLTOLUENE.
  // --------------------------------------------------------------
  fEJ200 = new G4Material("EJ200", 1.023*CLHEP::g/CLHEP::cm3, 2);
  fEJ200->AddElement(elH,  8.47*CLHEP::perCent);
  fEJ200->AddElement(elC, 91.53*CLHEP::perCent);
  fEJ200->GetIonisation()->SetMeanExcitationEnergy(64.7*CLHEP::eV);

  fEJ204 = new G4Material("EJ204", 1.023*CLHEP::g/CLHEP::cm3, 2);
  fEJ204->AddElement(elH,  8.45*CLHEP::perCent);
  fEJ204->AddElement(elC, 91.55*CLHEP::perCent);
  fEJ204->GetIonisation()->SetMeanExcitationEnergy(64.7*CLHEP::eV);

  // SiPM: silicon body; optically only its entrance window matters
  // (RINDEX set in BuildOpticalProperties). Photons are killed on entry and
  // detected with the PDE in SipmBarSiPMSD.
  fSipmMat = nist->FindOrBuildMaterial("G4_Si");

  // Tungsten converter: pure absorber, no optical properties.
  fTungstenMat = nist->FindOrBuildMaterial("G4_W");

  // Optical glue (socket mode). Epoxy-like composition; only the optics
  // matter for a 50 um film.
  auto* elO = nist->FindOrBuildElement("O");
  fGlueMat = new G4Material("OpticalGlue", 1.10*CLHEP::g/CLHEP::cm3, 3);
  fGlueMat->AddElement(elC, 72.0*CLHEP::perCent);
  fGlueMat->AddElement(elH,  7.0*CLHEP::perCent);
  fGlueMat->AddElement(elO, 21.0*CLHEP::perCent);

  // Near-contact wrap: thin non-scintillating layer index-matched to the
  // plastic, between the air film (coated surface) and the reflector.
  for (auto** m : {&fIndexMatchMat200, &fIndexMatchMat204}) {
    *m = new G4Material(m == &fIndexMatchMat200 ? "IndexMatchLayer_EJ200"
                                                 : "IndexMatchLayer_EJ204",
                        1.023*CLHEP::g/CLHEP::cm3, 2);
    (*m)->AddElement(elH,  8.46*CLHEP::perCent);
    (*m)->AddElement(elC, 91.54*CLHEP::perCent);
  }
}

// ----------------------------------------------------------------
// Converts a bi-exponential tau_r into Geant4's SCINTILLATIONRISETIME.
G4double SipmBarDetectorConstruction::G4RiseTime(G4double tauR, G4double tauD)
{
  if (tauR <= 0.) return 0.;            // 0 -> pure exponential in Geant4
  if (tauR >= tauD) {
    G4Exception("SipmBarDetectorConstruction::G4RiseTime", "Optics01",
                FatalException,
                "/sipm/optics/.../riseTime must be smaller than decayTime.");
  }
  return tauR * tauD / (tauD - tauR);
}

// ----------------------------------------------------------------
//  Optical properties of all materials, Birks constants, tile-face surface
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::BuildOpticalProperties()
{
  using namespace SipmOptics;
  const std::vector<G4double> E = EnergyGrid();     // increasing energy
  const std::size_t n = E.size();
  const auto lambdaOf = [](G4double e) { return kHc / e; };   // nm

  // ---- scintillators ------------------------------------------------------
  const auto buildScint = [&](G4Material* mat, ScintType type) {
    const ScintOptics& o = Optics(type);
    auto* mpt = new G4MaterialPropertiesTable();

    std::vector<G4double> rindex(n), absl(n), emis(n), wlsAbs(n);
    for (std::size_t i = 0; i < n; ++i) {
      const G4double lam = lambdaOf(E[i]);
      rindex[i] = fDispersion ? RIndexPVT(type == kEJ204, lam) : 1.58;
      absl[i]   = o.absLength;
      // datasheet spectra are per unit wavelength; Geant4 wants them per
      // unit energy: S(E) = S(lambda) * lambda^2 / hc (normalised by G4)
      emis[i]   = EmissionPerNm(type == kEJ204, lam) * lam * lam;
      // self-absorption edge, anchored at 372 nm (measured), e-folding
      // width fWlsEdgeWidth (assumed), capped at 100 m
      const G4double x = (lam * CLHEP::nm - 372. * CLHEP::nm) / fWlsEdgeWidth;
      wlsAbs[i] = std::min(o.wlsAbs372 * std::exp(std::min(x, 50.)),
                           100. * CLHEP::m);
    }
    mpt->AddProperty("RINDEX",                  E, rindex);
    mpt->AddProperty("ABSLENGTH",               E, absl,   true, true);
    mpt->AddProperty("SCINTILLATIONCOMPONENT1", E, emis,   true, true);
    // No RAYLEIGH: the datasheet attenuation length is the total.

    mpt->AddConstProperty("SCINTILLATIONYIELD",         o.yield);
    mpt->AddConstProperty("RESOLUTIONSCALE",            1.0);
    // Decay off: both time constants 0 (a rise time with zero decay would
    // make Geant4's time sampling loop forever).
    // cascade4: Geant4 emits with no delay; the SiPM SD adds the cascade.
    const G4bool   g4Timing = fDecayEnabled && !fCascadeEmission;
    const G4double decay = g4Timing ? o.decayTime : 0.;
    const G4double rise  =
        g4Timing ? G4RiseTime(o.riseTime, o.decayTime) : 0.;
    mpt->AddConstProperty("SCINTILLATIONTIMECONSTANT1", decay);
    mpt->AddConstProperty("SCINTILLATIONRISETIME1",     rise);
    // Self-absorption re-emission delay: the fluor decay time, or the last
    // (emission) step of the cascade, so each re-emission adds one more
    // emission delay on top of the cascade added at the SiPM.
    const G4double wlsDelay = !fDecayEnabled   ? 0.
                            : fCascadeEmission ? fCascadeTau[3]
                                               : o.decayTime;
    mpt->AddConstProperty("SCINTILLATIONYIELD1",        1.0);

    if (fSelfAbsorption) {
      // The secondary fluor absorbs the blue tail of its own emission and
      // re-emits it (same spectrum, energy below the absorbed one, delay
      // = fluor decay time, probability fWlsQY).
      mpt->AddProperty("WLSABSLENGTH", E, wlsAbs);
      mpt->AddProperty("WLSCOMPONENT", E, emis,   true, true);
      mpt->AddConstProperty("WLSTIMECONSTANT",       wlsDelay);
      mpt->AddConstProperty("WLSMEANNUMBERPHOTONS",  fWlsQY);
    }
    mat->SetMaterialPropertiesTable(mpt);

    // Birks quenching: applied by G4Scintillation through G4EmSaturation,
    // which G4OpticalPhysics attaches automatically. It acts only on
    // materials with a non-zero Birks constant.
    mat->GetIonisation()->SetBirksConstant(fBirksEnabled ? o.birks : 0.);
  };
  buildScint(fEJ200, kEJ200);
  buildScint(fEJ204, kEJ204);

  // ---- constant-index materials ------------------------------------------
  const auto constIndex = [&](G4Material* mat, G4double nIdx,
                              G4double absLen) {
    auto* mpt = new G4MaterialPropertiesTable();
    std::vector<G4double> r(n, nIdx);
    mpt->AddProperty("RINDEX", E, r);
    if (absLen > 0.) {
      std::vector<G4double> a(n, absLen);
      mpt->AddProperty("ABSLENGTH", E, a);
    }
    mat->SetMaterialPropertiesTable(mpt);
  };
  constIndex(fWorldMat, 1.000293, -1.);
  constIndex(fGlueMat,  fGlueRIndex, 1.0 * CLHEP::m);
  constIndex(fSipmMat,  fSipmWindowRIndex, -1.);

  // ---- near-contact side wrap (only used when fSideContactGap > 0) -------
  // The layer's RINDEX must be identical to the plastic: any index step at
  // Geant4's coated surface gives NaN polarisations.
  for (G4bool ej204 : {false, true}) {
    auto* mpt = new G4MaterialPropertiesTable();
    std::vector<G4double> r(n);
    for (std::size_t i = 0; i < n; ++i)
      r[i] = fDispersion ? RIndexPVT(ej204, lambdaOf(E[i])) : 1.58;   // as buildScint
    mpt->AddProperty("RINDEX", E, r);
    mpt->AddProperty("ABSLENGTH", E, std::vector<G4double>(n, 1.0 * CLHEP::m));
    (ej204 ? fIndexMatchMat204 : fIndexMatchMat200)->SetMaterialPropertiesTable(mpt);
  }
  if (fSideContactGap > 0.) {
    fContactFilmSurface = new G4OpticalSurface("SideContactAirFilm");
    fContactFilmSurface->SetType(coated);
    fContactFilmSurface->SetModel(unified);
    fContactFilmSurface->SetFinish(polished);
    auto* t = new G4MaterialPropertiesTable();
    t->AddProperty("COATEDRINDEX", E, std::vector<G4double>(n, 1.000293));
    t->AddConstProperty("COATEDTHICKNESS", fSideContactGap);
    t->AddConstProperty("COATEDFRUSTRATEDTRANSMISSION", 1.);
    fContactFilmSurface->SetMaterialPropertiesTable(t);

    // Perfect mirror on the two end faces of the 1 um layer: light trapped
    // in the layer (beyond the reflector's own critical angle) must find its
    // way back through the film, not escape through the layer's ends.
    fContactEndMirror = new G4OpticalSurface("SideContactLayerEnds");
    fContactEndMirror->SetType(dielectric_metal);
    fContactEndMirror->SetModel(unified);
    fContactEndMirror->SetFinish(polished);
    auto* m = new G4MaterialPropertiesTable();
    m->AddProperty("REFLECTIVITY", E, std::vector<G4double>(n, 1.0));
    m->AddProperty("EFFICIENCY",   E, std::vector<G4double>(n, 0.0));
    fContactEndMirror->SetMaterialPropertiesTable(m);
  }
  // The film itself is handled by SipmFilmBoundaryProcess (see
  // SipmFilmBoundary.hh): Geant4's coated model gives NaN polarisations here.
  SipmFilm::Configure((fSideContactGap > 0. && fSideFinish != kSidePaint)
                          ? fContactFilmSurface : nullptr,
                      fSideContactGap, 1.000293);

  // ---- tile face -> air: slightly rough polished surface ------------------
  // Microfacets of width sigma_alpha; SPECULARLOBECONSTANT = 1 keeps every
  // reflection specular about the facet (not Lambertian).
  if (fFaceRoughness > 0.) {
    fFaceSurface = new G4OpticalSurface("TileFaceSurface");
    fFaceSurface->SetType(dielectric_dielectric);
    fFaceSurface->SetModel(unified);
    fFaceSurface->SetFinish(ground);
    fFaceSurface->SetSigmaAlpha(fFaceRoughness / CLHEP::rad);
    auto* t = new G4MaterialPropertiesTable();
    std::vector<G4double> one(n, 1.), zero(n, 0.);
    t->AddProperty("SPECULARLOBECONSTANT",  E, one,  true, true);
    t->AddProperty("SPECULARSPIKECONSTANT", E, zero);
    t->AddProperty("BACKSCATTERCONSTANT",   E, zero);
    fFaceSurface->SetMaterialPropertiesTable(t);
  }
}

// ----------------------------------------------------------------
//  Optical surfaces. The side and face reflectors made here are
//  placeholders; ConfigureReflectors() replaces them with the macro choice.
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::AssignSurfaceProperties()
{
  G4double photonEnergies[kNOpt] = {
    2.00 * CLHEP::eV,
    2.50 * CLHEP::eV,
    2.90 * CLHEP::eV,
    3.10 * CLHEP::eV,
    3.40 * CLHEP::eV
  };

  // --------------------------------------------------------------
  //  Side wrap (placeholder)
  // --------------------------------------------------------------
  fTeflonSurface = new G4OpticalSurface("TeflonSurface");
  fTeflonSurface->SetType(dielectric_metal);
  fTeflonSurface->SetModel(unified);
  fTeflonSurface->SetFinish(groundfrontpainted);
  {
    auto* t = new G4MaterialPropertiesTable();
    G4double reflectivity[kNOpt] = {0.99, 0.99, 0.99, 0.99, 0.99};
    G4double efficiency[kNOpt]   = {0.0,  0.0,  0.0,  0.0,  0.0};
    t->AddProperty("REFLECTIVITY", photonEnergies, reflectivity, kNOpt, true, true);
    t->AddProperty("EFFICIENCY",   photonEnergies, efficiency,   kNOpt, true, true);
    fTeflonSurface->SetMaterialPropertiesTable(t);
  }

  // --------------------------------------------------------------
  //  Top/bottom mirror (placeholder)
  // --------------------------------------------------------------
  fTopMirrorSurface = new G4OpticalSurface("TopMirrorSurface");
  fTopMirrorSurface->SetType(dielectric_metal);
  fTopMirrorSurface->SetModel(unified);
  fTopMirrorSurface->SetFinish(polished);
  {
    auto* t = new G4MaterialPropertiesTable();
    G4double reflectivity[kNOpt] = {0.80, 0.80, 0.80, 0.80, 0.80};
    G4double efficiency[kNOpt]   = {0.0,  0.0,  0.0,  0.0,  0.0};
    t->AddProperty("REFLECTIVITY", photonEnergies, reflectivity, kNOpt, true, true);
    t->AddProperty("EFFICIENCY",   photonEnergies, efficiency,   kNOpt, true, true);
    fTopMirrorSurface->SetMaterialPropertiesTable(t);
  }

  // --------------------------------------------------------------
  //  Scintillator → SiPM coupling (polished dielectric-dielectric)
  // --------------------------------------------------------------
  fScintToSipmSurface = new G4OpticalSurface("ScintToSiPMSurface");
  fScintToSipmSurface->SetType(dielectric_dielectric);
  fScintToSipmSurface->SetModel(unified);
  fScintToSipmSurface->SetFinish(polished);
}

// ----------------------------------------------------------------
//  Side and top/bottom reflector surfaces from the macro settings
//  (models: see SipmReflectors.hh).
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::ConfigureReflectors()
{
  using SipmReflectors::Type;
  const auto inRange = [](G4double r) { return r >= 0. && r <= 1.; };
  if (!inRange(fSideReflectivity) || !inRange(fFaceReflectivity) ||
      !inRange(fEsrReflectivity))
    G4Exception("SipmBarDetectorConstruction::ConfigureReflectors", "Side02",
                FatalException,
                "/sipm/det/sideReflectivity, faceReflectivity and "
                "/sipm/optics/esrReflectivity must be between 0 and 1.");

  SipmReflectors::Params p;
  p.teflonIndex     = fTeflonIndex;
  p.teflonRoughness = fTeflonRoughness / CLHEP::rad;
  p.esrPlateau      = fEsrReflectivity;
  p.esrCutoff       = fEsrCutoff;

  const Type teflon = fTeflonFresnel ? Type::Teflon : Type::Lambertian;

  // Top and bottom faces (one surface for both).
  Type face = Type::Flat;
  switch (fFaceReflector) {
    case kFaceEsr:       face = Type::ESR;       break;
    case kFaceAluminium: face = Type::Aluminium; break;
    case kFaceTeflon:    face = teflon;          break;
    default:             face = Type::Flat;      break;
  }
  fTopMirrorSurface = SipmReflectors::Make(face, "FaceReflector",
                                           fFaceReflectivity, p);
  if (fFaceReflector == kFaceEsr && fFaceGap <= 0.)
    G4Exception("SipmBarDetectorConstruction::ConfigureReflectors", "Face02",
                JustWarning,
                "faceReflector esr with faceGap 0: ESR is modelled as in AIR "
                "(angle-independent). In optical contact with the plastic a "
                "real ESR leaks at large angles, which is not simulated. "
                "Use /sipm/det/faceGap (e.g. 50 um) for a film laid on the "
                "tile.");

  // Side faces: the wrap behind the 10 um air gap (all but paint), seen
  // from the air gap (fWorldPV -> wrap).
  Type side = teflon;
  switch (fSideFinish) {
    case kSideSheet:     side = Type::Flat;       break;
    case kSideEsr:       side = Type::ESR;        break;
    case kSideAluminium: side = Type::Aluminium;  break;
    case kSidePaint:     side = Type::Lambertian; break;   // backstop only
    default:             side = teflon;           break;
  }
  fTeflonSurface = SipmReflectors::Make(side, "SideReflector",
                                        fSideReflectivity, p);

  // Paint: reflection AT the scintillator face. dielectric_dielectric with
  // groundfrontpainted = Lambertian reflection with probability
  // REFLECTIVITY, otherwise absorption; never refraction, so there is no
  // total internal reflection at the painted edges.
  if (fSideFinish == kSidePaint) {
    const auto E = SipmOptics::EnergyGrid();
    fPaintSurface = new G4OpticalSurface("SidePaintSurface");
    fPaintSurface->SetType(dielectric_dielectric);
    fPaintSurface->SetModel(unified);
    fPaintSurface->SetFinish(groundfrontpainted);
    auto* t = new G4MaterialPropertiesTable();
    t->AddProperty("REFLECTIVITY", E,
                   std::vector<G4double>(E.size(), fSideReflectivity));
    t->AddProperty("EFFICIENCY", E, std::vector<G4double>(E.size(), 0.));
    fPaintSurface->SetMaterialPropertiesTable(t);
  }
}

// ----------------------------------------------------------------
// Air world large enough for the honeycomb, tungsten and beam start.
void SipmBarDetectorConstruction::BuildWorld()
{
  // Transverse: cover the honeycomb, plus the tungsten margin when enabled.
  const G4double tungstenHalfXY =
      fTungstenEnabled ? (fHoneycombExtent + fTungstenMargin) : 0.;
  const G4double halfXY =
      std::max(fHoneycombExtent, tungstenHalfXY) + 5.*CLHEP::cm;

  const G4double downstream = fNumPlanes * fPlaneSpacing;
  const G4double upstream   = std::abs(GetUpstreamFaceZ()) + 1.*CLHEP::mm;
  const G4double halfZ = std::max(downstream, upstream) + 5.*CLHEP::cm;

  auto* box  = new G4Box("World", halfXY, halfXY, halfZ);
  fWorldLV   = new G4LogicalVolume(box, fWorldMat, "WorldLogical");
  fWorldPV   = new G4PVPlacement(nullptr, {}, fWorldLV, "World",
                                  nullptr, false, 0);
  auto* vis = new G4VisAttributes();
  vis->SetVisibility(false);
  fWorldLV->SetVisAttributes(vis);
}

// ----------------------------------------------------------------
//  Logical volume of one hexagonal tile, optionally with the socket pocket.
//  Wraps and mirrors are separate volumes placed by BuildPlanes().
// ----------------------------------------------------------------
G4LogicalVolume* SipmBarDetectorConstruction::MakeScintillatorLV(
  const G4String& name, G4Material* scintMat, G4double thickness,
  const G4ThreeVector* pocketHalf, const G4ThreeVector& pocketPos)
{
  G4double zPlanes[] = {-thickness/2., thickness/2.};
  G4double rInner[]  = {0., 0.};
  G4double rOuter[]  = {GetHexApothem(), GetHexApothem()};

  auto* hexSolid = new G4Polyhedra(name, 0., 360.*CLHEP::deg, 6, 2,
                                    zPlanes, rInner, rOuter);

  // Socket mode: cut the SiPM pocket out of the +z face. The LV name must
  // keep the "Scint" prefix (used by the stepping action and the map SD).
  G4VSolid* solid = hexSolid;
  if (pocketHalf) {
    auto* pocketBox = new G4Box(name + "SocketCut",
                                pocketHalf->x(), pocketHalf->y(),
                                pocketHalf->z());
    solid = new G4SubtractionSolid(name + "Socketed", hexSolid, pocketBox,
                                   nullptr, pocketPos);
  }
  auto* scintLV = new G4LogicalVolume(solid, scintMat, name + "LV");

  G4Colour col = (scintMat == fEJ200)  ? G4Colour(0.1,0.7,0.1,0.3)
                                       : G4Colour(0.0,0.5,1.0,1.0);
  auto* scintVis = new G4VisAttributes(col);
  scintVis->SetForceSolid(true);
  scintLV->SetVisAttributes(scintVis);

  return scintLV;
}

// ----------------------------------------------------------------
//  Places every tile with its SiPMs, side wrap and top/bottom mirrors, and
//  creates the optical border surfaces between them.
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::BuildPlanes()
{
  // With the photon map on, a thin "skin" of the same material is split
  // off the +z face of every tile (no optical surface in between, so the
  // light transport is unchanged).
  ConfigureReflectors();

  const G4double skinT = fMapEnabled ? fMapSkinThickness : 0.;
  const G4double bulkT = fHexThickness - skinT;

  if (bulkT <= 0.) {
    G4Exception("SipmBarDetectorConstruction::BuildPlanes", "MapSkin",
                FatalException,
                "/sipm/map/skinThickness is >= the tile thickness.");
  }

  // Bulk and skin centres relative to the tile centre.
  const G4double bulkZ = -fHexThickness/2. + bulkT/2.;
  const G4double skinZ =  fHexThickness/2. - skinT/2.;

  // ---- Single-SiPM socket (optional) -------------------------------------
  // Tile-local z (origin at the tile centre, +z = top face at fHexThickness/2):
  //
  //   tile top face  : zTop
  //   pocket floor   : zTop - depth
  //   glue           : [zTop - depth, zTop - depth + glue]
  //   SiPM           : [zTop - depth + glue, zTop - depth + glue + sipmT]
  //
  // The cut box extends 1 mm above the top face to avoid coincident faces.
  const G4bool socket = IsSocketActive();
  const G4double zTop = fHexThickness / 2.;
  G4ThreeVector pocketHalf;        // half-lengths of the cut box
  G4double pocketCentreTile = 0.;  // cut-box centre, tile-local z
  if (socket) {
    const G4double hx = 0.5 * fSocketSizeX;
    const G4double hy = 0.5 * fSocketSizeY;
    const G4double tol = 1.e-9 * CLHEP::mm;
    const G4bool fitsInHex =
        hx > 0. && hy > 0. &&
        hy <= GetHexApothem() + tol &&
        hx * std::sqrt(3.) / 2. + hy / 2. <= GetHexApothem() + tol;
    if (!fitsInHex)
      G4Exception("SipmBarDetectorConstruction::BuildPlanes", "Socket01",
                  FatalException,
                  "/sipm/socket/sipmSizeX/Y: the SiPM footprint does not fit "
                  "inside the hexagonal tile.");
    if (fSocketDepth <= 0. || fSocketDepth >= fHexThickness)
      G4Exception("SipmBarDetectorConstruction::BuildPlanes", "Socket02",
                  FatalException,
                  "/sipm/socket/depth must be > 0 and < the tile thickness.");
    if (fSocketGlueThickness < 0. || fSocketGlueThickness >= fSocketDepth)
      G4Exception("SipmBarDetectorConstruction::BuildPlanes", "Socket03",
                  FatalException,
                  "/sipm/socket/glueThickness must be >= 0 and smaller than "
                  "the socket depth.");
    if (fSocketSipmThickness <= 0.)
      G4Exception("SipmBarDetectorConstruction::BuildPlanes", "Socket04",
                  FatalException,
                  "/sipm/socket/sipmThickness must be > 0.");

    const G4double ext = 1.0 * CLHEP::mm;
    pocketHalf       = G4ThreeVector(hx, hy, 0.5 * (fSocketDepth + ext));
    pocketCentreTile = zTop - fSocketDepth + pocketHalf.z();
  }

  // Strip mode: the 24 mm long strip must fit on the hexagon.
  if (fSipmEnabled && !socket) {
    const G4double hx = kSipmSide_x / 2.;
    const G4double hy = (kSipmsPerCell * kSipmSide_y
                         + (kSipmsPerCell - 1) * kSipmGap) / 2.;
    const G4double a  = GetHexApothem() + 1.e-9 * CLHEP::mm;
    if (hy > a || hx * std::sqrt(3.) / 2. + hy / 2. > a) {
      G4ExceptionDescription msg;
      msg << "The 8-SiPM strip (" << 2*hx/CLHEP::mm << " x " << 2*hy/CLHEP::mm
          << " mm) does not fit on a hexagon of side "
          << fHexSide/CLHEP::mm << " mm (flat-to-flat "
          << 2*GetHexApothem()/CLHEP::mm << " mm). Use a larger "
          << "/sipm/det/hexSide, /sipm/socket/enable true, or "
          << "/sipm/det/sipmEnable false.";
      G4Exception("SipmBarDetectorConstruction::BuildPlanes", "HexSize01",
                  FatalException, msg);
    }
  }

  // The pocket position in the frame of each piece (bulk, skin).
  const G4ThreeVector* bulkPocket = socket ? &pocketHalf : nullptr;
  const G4ThreeVector  bulkPocketPos(0., 0., pocketCentreTile - bulkZ);
  const G4ThreeVector  skinPocketPos(0., 0., pocketCentreTile - skinZ);

  fScintLV_EJ200 = MakeScintillatorLV("ScintEJ200", fEJ200, bulkT,
                                      bulkPocket, bulkPocketPos);
  fScintLV_EJ204 = MakeScintillatorLV("ScintEJ204", fEJ204, bulkT,
                                      bulkPocket, bulkPocketPos);
  if (fMapEnabled) {
    fSkinLV_EJ200 = MakeScintillatorLV("ScintEJ200Skin", fEJ200, skinT,
                                       bulkPocket, skinPocketPos);
    fSkinLV_EJ204 = MakeScintillatorLV("ScintEJ204Skin", fEJ204, skinT,
                                       bulkPocket, skinPocketPos);
  }

  // ---- shared SiPM logical volume ----
  // Strip mode: 4.2 x 3.0 x 0.5 mm sitting ON the top face.
  // Socket mode: sizeX x sizeY x sipmThickness sitting IN the pocket.
  const G4double sensorHalf_x = socket ? 0.5 * fSocketSizeX : kSipmSide_x / 2.;
  const G4double sensorHalf_y = socket ? 0.5 * fSocketSizeY : kSipmSide_y / 2.;
  const G4double sensorHalf_z = socket ? 0.5 * fSocketSipmThickness
                                       : kSipmThickness / 2.;
  auto* sipmBox = new G4Box("SiPM", sensorHalf_x, sensorHalf_y, sensorHalf_z);
  fSipmLV = new G4LogicalVolume(sipmBox, fSipmMat, "SiPMLV");
  auto* sipmVis = new G4VisAttributes(G4Colour(0.8,0.2,0.2,0.7));
  sipmVis->SetForceSolid(true);
  fSipmLV->SetVisAttributes(sipmVis);

  // ---- glue film at the socket floor (socket mode, glue > 0 only) ----
  G4LogicalVolume* glueLV = nullptr;
  if (socket && fSocketGlueThickness > 0.) {
    auto* glueBox = new G4Box("SocketGlue", sensorHalf_x, sensorHalf_y,
                              0.5 * fSocketGlueThickness);
    glueLV = new G4LogicalVolume(glueBox, fGlueMat, "SocketGlueLV");
    auto* glueVis = new G4VisAttributes(G4Colour(1.0, 0.8, 0.0, 0.8));
    glueVis->SetForceSolid(true);
    glueLV->SetVisAttributes(glueVis);
  }

  // ---- top mirror: hexagon with a hole for the SiPMs ----
  // Strip mode: slot for the strip with 0.1 mm clearance.
  // Socket mode: hole exactly the SiPM footprint.
  const G4double mirrorThickness = fMirrorThickness;
  const G4double stripHalfX = socket
      ? sensorHalf_x
      : kSipmSide_x / 2. + 0.1 * CLHEP::mm;
  const G4double stripHalfY = socket
      ? sensorHalf_y
      : (kSipmsPerCell * kSipmSide_y
         + (kSipmsPerCell - 1) * kSipmGap) / 2. + 0.1 * CLHEP::mm;

  G4double mzPlanes[] = {-mirrorThickness/2., mirrorThickness/2.};
  G4double mrInner[]  = {0., 0.};
  G4double mrOuter[]  = {GetHexApothem(), GetHexApothem()};
  auto* mirrorHex = new G4Polyhedra("MirrorHex", 0., 360.*CLHEP::deg, 6, 2,
                                     mzPlanes, mrInner, mrOuter);

  // SiPMs disabled: uncut mirror.
  G4VSolid* topMirrorSolid = mirrorHex;
  if (fSipmEnabled) {
    auto* stripBox = new G4Box("MirrorStripCut",
                                stripHalfX, stripHalfY, mirrorThickness);
    topMirrorSolid = new G4SubtractionSolid("TopMirrorSolid",
                                             mirrorHex, stripBox,
                                             nullptr, G4ThreeVector(0,0,0));
  }
  auto* topMirrorLV = new G4LogicalVolume(topMirrorSolid, fWorldMat,
                                           "TopMirrorLV");
  auto* mirrorVis = new G4VisAttributes(G4Colour(0.8, 0.8, 0.8, 0.5));
  mirrorVis->SetForceSolid(true);
  topMirrorLV->SetVisAttributes(mirrorVis);

  // ---- bottom mirror: full hexagon (no cutout) ----
  auto* botMirrorLV = new G4LogicalVolume(mirrorHex, fWorldMat,
                                           "BotMirrorLV");
  botMirrorLV->SetVisAttributes(mirrorVis);

  // ---- side wrap: hexagonal tube around the tile ----
  // Behind a 10 um air gap (TIR at the plastic first); paint touches the
  // plastic (no gap).
  const G4bool   paint         = (fSideFinish == kSidePaint);
  // Near-contact wrap: no air volume; the wrap starts right behind the 1 um
  // index-matched layer, and the air film exists only in the coated surface.
  const G4bool   contact       = !paint && fSideContactGap > 0.;
  const G4double airGap        = paint ? 0. : (contact ? fContactLayerT
                                                       : kTeflonAirGap);
  const G4double wrapThickness = kTeflonWrap;

  G4double tzPlanes[] = {-fHexThickness/2., fHexThickness/2.};

  G4double trInner[]  = {GetHexApothem() + airGap,
                         GetHexApothem() + airGap};

  G4double trOuter[]  = {GetHexApothem() + airGap + wrapThickness,
                         GetHexApothem() + airGap + wrapThickness};

  auto* teflonSolid = new G4Polyhedra("TeflonWrap", 0., 360.*CLHEP::deg, 6, 2,
                                       tzPlanes, trInner, trOuter);
  auto* teflonLV = new G4LogicalVolume(teflonSolid, fWorldMat, "TeflonLV");

  G4LogicalVolume* layerLV200 = nullptr;
  G4LogicalVolume* layerLV204 = nullptr;
  if (contact) {
    G4double lInner[] = {GetHexApothem(), GetHexApothem()};
    G4double lOuter[] = {GetHexApothem() + fContactLayerT,
                         GetHexApothem() + fContactLayerT};
    auto* layerSolid = new G4Polyhedra("ContactLayer", 0., 360.*CLHEP::deg, 6, 2,
                                       tzPlanes, lInner, lOuter);
    layerLV200 = new G4LogicalVolume(layerSolid, fIndexMatchMat200, "ContactLayer200LV");
    layerLV204 = new G4LogicalVolume(layerSolid, fIndexMatchMat204, "ContactLayer204LV");
    layerLV200->SetVisAttributes(G4VisAttributes::GetInvisible());
    layerLV204->SetVisAttributes(G4VisAttributes::GetInvisible());
  }
  auto* teflonVis = new G4VisAttributes(G4Colour(0.95, 0.95, 0.95, 0.4));
  teflonVis->SetForceSolid(true);
  teflonLV->SetVisAttributes(teflonVis);

  // ---- placement loop ----
  fScintPVs.resize(fCellsPerPlane * fNumPlanes, nullptr);
  fSipmPVs.resize(fTotalSipms, nullptr);
  fSipmPositions.resize(fTotalSipms);
  fPlaneTypes.resize(fNumPlanes, kEJ200);

  const G4double pitch    = kSipmSide_y + kSipmGap;
  const G4double totalLen = kSipmsPerCell * kSipmSide_y
                          + (kSipmsPerCell - 1) * kSipmGap;
  const G4double firstY   = -totalLen / 2. + kSipmSide_y / 2.;

  // Strip SiPMs sit in the mirror slot with their bottom face touching the
  // tile top face (needed for the scint -> SiPM border surface).
  const G4double sipmZOffset = fHexThickness/2. + kSipmThickness/2.;

  // Socket mode: glue on the pocket floor, SiPM on the glue (tile-local z).
  const G4double pocketFloorZ = zTop - fSocketDepth;
  const G4double glueZOffset  = pocketFloorZ + 0.5 * fSocketGlueThickness;
  const G4double sockSipmZOff = pocketFloorZ + fSocketGlueThickness
                              + 0.5 * fSocketSipmThickness;

  // mirror Z positions relative to scintillator center
  // (fFaceGap > 0: thin air gap between the plastic and the mirror)
  const G4double topMirrorZ =  fHexThickness/2. + fFaceGap + mirrorThickness/2.;
  const G4double botMirrorZ = -fHexThickness/2. - fFaceGap - mirrorThickness/2.;

  for (G4int p = 0; p < fNumPlanes; ++p)
  {
    const G4double planeZ = p * fPlaneSpacing;
    const ScintType type  = fPlaneTypes[p];
    auto* scintLV = (type == kEJ200) ? fScintLV_EJ200 : fScintLV_EJ204;
    auto* skinLV  = (type == kEJ200) ? fSkinLV_EJ200  : fSkinLV_EJ204;

    for (G4int c = 0; c < fCellsPerPlane; ++c)
    {
      const G4int idx = p * fCellsPerPlane + c;
      const auto tag  = "P" + std::to_string(p) + "C" + std::to_string(c);
      const auto& off = fCellOffsets[c];

      const G4ThreeVector cellPos(off.x(), off.y(), planeZ);

      // (1) Scintillator bulk
      auto* scintPV = new G4PVPlacement(nullptr,
                                         cellPos + G4ThreeVector(0, 0, bulkZ),
                                         scintLV,
                                         "Scint_" + tag, fWorldLV, false, idx);
      fScintPVs[idx] = scintPV;

      // (1b) Scintillator skin (map mode only), no surface to the bulk.
      G4VPhysicalVolume* skinPV = nullptr;
      if (fMapEnabled) {
        skinPV = new G4PVPlacement(nullptr,
                                    cellPos + G4ThreeVector(0, 0, skinZ),
                                    skinLV,
                                    "ScintSkin_" + tag, fWorldLV, false, idx);
      }

      // Volume at the tile's +z face: the top mirror and SiPM surfaces
      // must be defined against this one.
      G4VPhysicalVolume* topPV = fMapEnabled ? skinPV : scintPV;

      // (2) Top mirror plate (with SiPM strip cutout when sensors are on)
      auto* topMirrorPV = new G4PVPlacement(nullptr,
        cellPos + G4ThreeVector(0, 0, topMirrorZ),
        topMirrorLV, "TopMirror_" + tag, fWorldLV, false, idx);

      // Mirror surface on plastic -> mirror (in contact) or air -> mirror.
      if (fFaceGap > 0.)
        new G4LogicalBorderSurface("AirToTopMirror_" + tag,
                                    fWorldPV, topMirrorPV, fTopMirrorSurface);
      else
        new G4LogicalBorderSurface("ScintToTopMirror_" + tag,
                                    topPV, topMirrorPV, fTopMirrorSurface);

      // (3) Bottom mirror plate (full hex, no cutout)
      auto* botMirrorPV = new G4PVPlacement(nullptr,
        cellPos + G4ThreeVector(0, 0, botMirrorZ),
        botMirrorLV, "BotMirror_" + tag, fWorldLV, false, idx);

      if (fFaceGap > 0.)
        new G4LogicalBorderSurface("AirToBotMirror_" + tag,
                                    fWorldPV, botMirrorPV, fTopMirrorSurface);
      else
        new G4LogicalBorderSurface("ScintToBotMirror_" + tag,
                                    scintPV, botMirrorPV, fTopMirrorSurface);

      // Rough surface on tile faces that touch air, both directions.
      if (fFaceSurface) {
        new G4LogicalBorderSurface("ScintFace_" + tag,
                                    scintPV, fWorldPV, fFaceSurface);
        new G4LogicalBorderSurface("AirScintFace_" + tag,
                                    fWorldPV, scintPV, fFaceSurface);
        if (skinPV) {
          new G4LogicalBorderSurface("SkinFace_" + tag,
                                      skinPV, fWorldPV, fFaceSurface);
          new G4LogicalBorderSurface("AirSkinFace_" + tag,
                                      fWorldPV, skinPV, fFaceSurface);
        }
      }

      // (4) Side wrap (Teflon / sheet / paint), separated from the
      //     scintillator by the 10 micrometer air gap (none for paint).
      auto* teflonPV = new G4PVPlacement(nullptr, cellPos,
                                         teflonLV, "Teflon_" + tag,
                                         fWorldLV, false, idx);

      // The air gap belongs to the world, so the wrap surface is
      // world -> wrap.
      new G4LogicalBorderSurface("AirToTeflon_" + tag,
                                  fWorldPV, teflonPV,
                                  fTeflonSurface);

      // Near-contact wrap: plastic | air film (coated surface, both
      // directions) | 1 um index-matched layer | reflector surface | wrap.
      if (contact) {
        auto* layerPV = new G4PVPlacement(nullptr, cellPos,
                                          type == kEJ204 ? layerLV204 : layerLV200,
                                          "ContactLayer_" + tag, fWorldLV,
                                          false, idx);
        new G4LogicalBorderSurface("ScintToFilm_" + tag, scintPV, layerPV,
                                    fContactFilmSurface);
        new G4LogicalBorderSurface("FilmToScint_" + tag, layerPV, scintPV,
                                    fContactFilmSurface);
        if (skinPV) {
          new G4LogicalBorderSurface("SkinToFilm_" + tag, skinPV, layerPV,
                                      fContactFilmSurface);
          new G4LogicalBorderSurface("FilmToSkin_" + tag, layerPV, skinPV,
                                      fContactFilmSurface);
        }
        new G4LogicalBorderSurface("LayerToWrap_" + tag, layerPV, teflonPV,
                                    fTeflonSurface);
        new G4LogicalBorderSurface("LayerEnds_" + tag, layerPV, fWorldPV,
                                    fContactEndMirror);
      }

      // Paint mode: painted surface directly on tile -> wrap.
      if (paint) {
        new G4LogicalBorderSurface("ScintToPaint_" + tag,
                                    scintPV, teflonPV, fPaintSurface);
        if (skinPV)
          new G4LogicalBorderSurface("SkinToPaint_" + tag,
                                      skinPV, teflonPV, fPaintSurface);
      }

      // (5a) Socket mode: one SiPM on a glue film in the pocket. Copy
      // number = tile index. Photons entering the package sides are
      // absorbed without being counted.
      if (socket) {
        const G4int sipmIdx = idx;
        const auto sipmTag  = tag + "S0";

        G4VPhysicalVolume* gluePV = nullptr;
        if (glueLV) {
          gluePV = new G4PVPlacement(nullptr,
              G4ThreeVector(off.x(), off.y(), planeZ + glueZOffset),
              glueLV, "SocketGlue_" + tag, fWorldLV, false, idx);
        }

        const G4ThreeVector sipmPos(off.x(), off.y(), planeZ + sockSipmZOff);
        auto* sipmPV = new G4PVPlacement(nullptr, sipmPos, fSipmLV,
                                          "SiPM_" + sipmTag, fWorldLV,
                                          false, sipmIdx);
        fSipmPVs[sipmIdx]       = sipmPV;
        fSipmPositions[sipmIdx] = sipmPos;

        // Volume under the SiPM's sensitive face: glue, or the pocket floor.
        G4VPhysicalVolume* belowPV =
            gluePV ? gluePV
                   : ((fMapEnabled && fSocketDepth <= skinT) ? skinPV : scintPV);
        new G4LogicalBorderSurface("SocketToSiPM_" + sipmTag,
                                    belowPV, sipmPV, fScintToSipmSurface);
        continue;   // no strip in socket mode
      }

      // (5b) SiPM array on top of mirror, in the cutout slot
      for (G4int s = 0; fSipmEnabled && s < kSipmsPerCell; ++s) {
        const G4int sipmIdx = idx * kSipmsPerCell + s;
        const auto sipmTag  = tag + "S" + std::to_string(s);
        const G4double yPos = off.y() + firstY + s * pitch;

        const G4ThreeVector sipmPos(off.x(), yPos, planeZ + sipmZOffset);
        auto* sipmPV = new G4PVPlacement(nullptr, sipmPos, fSipmLV,
                                          "SiPM_" + sipmTag, fWorldLV,
                                          false, sipmIdx);
        fSipmPVs[sipmIdx]       = sipmPV;
        fSipmPositions[sipmIdx] = sipmPos;

        new G4LogicalBorderSurface("ScintToSiPM_" + sipmTag,
                                    topPV, sipmPV, fScintToSipmSurface);
      }
    }
  }

  // ---- print the configuration ----
  G4cout << "\n=== SipmBarDetector Configuration ===" << G4endl;
  G4cout << "  Planes:         " << fNumPlanes << G4endl;
  G4cout << "  Rings:          " << fNumRings
         << " (" << fCellsPerPlane << " cells/plane)" << G4endl;
  G4cout << "  SiPM array:     "
         << (fSipmEnabled ? "ENABLED" : "DISABLED (mirror uncut)") << G4endl;
  G4cout << "  SiPMs/cell:     " << (fSipmEnabled ? GetSipmsPerCell() : 0) << G4endl;
  G4cout << "  Total SiPMs:    " << fTotalSipms << G4endl;
  if (!socket && fSipmEnabled) {
    G4cout << "  SiPM package:   " << kSipmSide_x/CLHEP::mm << " x "
           << kSipmSide_y/CLHEP::mm << " x " << kSipmThickness/CLHEP::mm
           << " mm, on the top face (no socket)" << G4endl;
    if (IsStripActiveAreaSet())
      G4cout << "    active area:  "
             << (fStripActiveX > 0. ? fStripActiveX : kSipmSide_x)/CLHEP::mm
             << " x "
             << (fStripActiveY > 0. ? fStripActiveY : kSipmSide_y)/CLHEP::mm
             << " mm, bottom face only" << G4endl;
    else
      G4cout << "    active area:  whole package, any face" << G4endl;
  }
  if (socket) {
    const G4double protrude =
        fSocketGlueThickness + fSocketSipmThickness - fSocketDepth;
    G4cout << "  SiPM socket:    ENABLED (1 SiPM at cell centre)" << G4endl;
    G4cout << "    SiPM size:    " << fSocketSizeX/CLHEP::mm << " x "
           << fSocketSizeY/CLHEP::mm << " x "
           << fSocketSipmThickness/CLHEP::mm << " mm" << G4endl;
    G4cout << "    pocket depth: " << fSocketDepth/CLHEP::mm << " mm" << G4endl;
    G4cout << "    glue:         " << fSocketGlueThickness/CLHEP::mm
           << " mm, n = " << fGlueRIndex << G4endl;
    G4cout << "    SiPM top is   " << std::abs(protrude)/CLHEP::mm << " mm "
           << (protrude >= 0. ? "above" : "below") << " the tile face"
           << G4endl;
  } else if (fSocketEnabled) {
    G4cout << "  SiPM socket:    requested but IGNORED (SiPM array disabled)"
           << G4endl;
  }
  if (fMapEnabled) {
    G4cout << "  Photon map:     ENABLED" << G4endl;
    G4cout << "    bin size:     " << fMapBinSize/CLHEP::mm << " mm" << G4endl;
    G4cout << "    grid:         " << fMapNBinsX << " x " << fMapNBinsY
           << " = " << GetMapNBins() << " bins  (span "
           << 2*GetMapHalfSpanX()/CLHEP::mm << " x "
           << 2*GetMapHalfSpanY()/CLHEP::mm << " mm)" << G4endl;
    G4cout << "    skin:         " << fMapSkinThickness/CLHEP::mm
           << " mm carved off the +z face" << G4endl;
    G4cout << "    time window:  " << fMapTimeWindow/CLHEP::ns
           << " ns after the primary enters the tile" << G4endl;
    G4cout << "    repeats:      "
           << (fMapCountRepeats ? "every arrival" : "first arrival per track")
           << G4endl;
    G4cout << "    PDE applied:  " << (fMapApplyPDE ? "yes" : "no") << G4endl;
    G4cout << "    tiles mapped: " << GetMapTileCount() << G4endl;
  } else {
    G4cout << "  Photon map:     disabled" << G4endl;
  }
  G4cout << "  Hex side:       " << fHexSide/CLHEP::mm << " mm  (vertex-to-vertex "
         << 2*fHexSide/CLHEP::mm << " mm, flat-to-flat "
         << 2*GetHexApothem()/CLHEP::mm << " mm)" << G4endl;
  G4cout << "  Hex thickness:  " << fHexThickness/CLHEP::mm << " mm" << G4endl;
  {
    using SipmReflectors::Type;
    const auto refl = [&](Type t, G4double R) {
      std::ostringstream o;
      o << SipmReflectors::Name(t);
      if (t == Type::Flat || t == Type::Lambertian) o << ", R = " << R;
      if (t == Type::Teflon)
        o << ", hemispherical R = " << R << " (diffuse albedo "
          << SipmReflectors::TeflonDiffuseAlbedo(R, fTeflonIndex)
          << ", PTFE n " << fTeflonIndex << ", facets "
          << fTeflonRoughness/CLHEP::deg << " deg)";
      if (t == Type::ESR)
        o << ", R " << fEsrReflectivity << " above " << fEsrCutoff/CLHEP::nm
          << " nm cut-off";
      if (t == Type::Aluminium)
        o << ", R(normal, air) "
          << SipmReflectors::AluminiumNormalR(420.*CLHEP::nm) << " at 420 nm";
      return o.str();
    };
    const Type teflon = fTeflonFresnel ? Type::Teflon : Type::Lambertian;
    const Type side = fSideFinish == kSideSheet ? Type::Flat
                    : fSideFinish == kSideEsr ? Type::ESR
                    : fSideFinish == kSideAluminium ? Type::Aluminium
                    : fSideFinish == kSidePaint ? Type::Lambertian : teflon;
    const Type face = fFaceReflector == kFaceEsr ? Type::ESR
                    : fFaceReflector == kFaceAluminium ? Type::Aluminium
                    : fFaceReflector == kFaceTeflon ? teflon : Type::Flat;
    G4cout << "  Side finish:    " << SideFinishName(fSideFinish) << "  ("
           << (fSideFinish == kSidePaint ? "optical contact, no air gap"
               : fSideContactGap > 0. ? "near contact through a thin air film"
                                      : "behind 10 um air gap")
           << "): " << refl(side, fSideReflectivity) << G4endl;
    G4cout << "  Top/bottom:     " << FaceReflectorName(fFaceReflector)
           << ": " << refl(face, fFaceReflectivity)
           << (fFaceGap > 0. ? ", behind an air gap of " : ", in contact")
           << (fFaceGap > 0. ? std::to_string(fFaceGap/CLHEP::um) + " um" : "")
           << G4endl;
    G4cout << "  SiPM PDE:       " << SipmPde::Describe() << ", x pdeScale "
           << fPdeScale << G4endl;
    G4cout << "  Emission time:  ";
    if (!fDecayEnabled)        G4cout << "off (decayEnable false)";
    else if (fCascadeEmission) G4cout << "4-step cascade, tau = "
        << fCascadeTau[0]/CLHEP::ps << ", " << fCascadeTau[1]/CLHEP::ps << ", "
        << fCascadeTau[2]/CLHEP::ps << ", " << fCascadeTau[3]/CLHEP::ps
        << " ps (added at the SiPM)";
    else                       G4cout << "Geant4 bi-exponential";
    G4cout << "; SPTR sigma = " << fSptrSigma/CLHEP::ps << " ps" << G4endl;
  }
  G4cout << "  Tile faces:     " << (fFaceSurface
             ? "rough polished, sigma_alpha = "
               + std::to_string(fFaceRoughness/CLHEP::deg) + " deg"
             : std::string("perfectly smooth")) << G4endl;
  {
    const auto* params = G4OpticalParameters::Instance();
    const auto onOff = [](G4bool b) { return b ? "ON" : "off"; };
    G4cout << "  Switches:       Cherenkov "
           << onOff(params->GetProcessActivation("Cerenkov"))
           << ", Birks " << onOff(fBirksEnabled)
           << ", rise time "
           << onOff(fDecayEnabled && params->GetScintFiniteRiseTime())
           << ", decay time " << onOff(fDecayEnabled)
           << "  (values below are not applied where off)" << G4endl;
  }
  for (auto t : {kEJ200, kEJ204}) {
    const ScintOptics& o = Optics(t);
    G4cout << "  " << (t == kEJ200 ? "EJ-200" : "EJ-204") << " optics:  "
           << o.yield*CLHEP::MeV << " ph/MeV, rise " << o.riseTime/CLHEP::ns
           << " ns (bi-exp tau_r; Geant4 RISETIME1 "
           << G4RiseTime(o.riseTime, o.decayTime)/CLHEP::ns << " ns), decay "
           << o.decayTime/CLHEP::ns << " ns, kB " << o.birks/(CLHEP::mm/CLHEP::MeV)
           << " mm/MeV, att. " << o.absLength/CLHEP::cm << " cm" << G4endl;
  }
  if (fSideFinish != kSidePaint)
    G4cout << "  Side contact:   "
           << (fSideContactGap > 0.
                 ? "NEAR CONTACT, air film " + std::to_string(fSideContactGap/CLHEP::um)
                   + " um (frustrated total internal reflection ON, SipmFilmBoundaryProcess)"
                 : std::string("off: 10 um air volume (no leak through the gap)"))
           << G4endl;
  G4cout << "  Optics:         n(lambda) " << (fDispersion ? "measured (BC-408/404)" : "flat 1.58")
         << ", self-absorption " << (fSelfAbsorption ? "ON" : "off")
         << ", PDE x " << fPdeScale << ", glue n " << fGlueRIndex
         << ", SiPM window n " << fSipmWindowRIndex << G4endl;
  G4cout << "  Plane spacing:  " << fPlaneSpacing/CLHEP::mm << " mm" << G4endl;
  G4cout << "  Optical grid:   " << SipmOptics::EnergyGrid().size()
         << " points (300-700 nm)" << G4endl;
  for (G4int p = 0; p < fNumPlanes; ++p)
    G4cout << "  Plane " << p << ":  "
           << (fPlaneTypes[p]==kEJ200 ? "EJ-200" : "EJ-204")
           << "  z=" << p*fPlaneSpacing/CLHEP::mm << " mm" << G4endl;
  G4cout << "====================================\n" << G4endl;
}

// ----------------------------------------------------------------
//  Tungsten plate in front of the first plane (beam along +z). Its back
//  face is fTungstenGap before the first plane; transverse half-size =
//  honeycomb extent + margin.
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::BuildTungsten()
{
  if (!fTungstenEnabled) return;

  const G4double tMM = GetTungstenThicknessMM();
  if (tMM <= 0.) {
    G4cout << "  Tungsten:       enabled but thickness = 0 -> not built"
           << G4endl;
    return;
  }

  const G4double halfXY = fHoneycombExtent + fTungstenMargin;
  auto* box = new G4Box("TungstenPlate", halfXY, halfXY, tMM / 2.);
  fTungstenLV = new G4LogicalVolume(box, fTungstenMat, "TungstenLV");

  // Center so the back face sits fTungstenGap in front of the cell assembly.
  const G4double zc = GetAssemblyFrontZ() - fTungstenGap - tMM / 2.;
  fTungstenPV = new G4PVPlacement(nullptr, G4ThreeVector(0., 0., zc),
                                   fTungstenLV, "TungstenPlate",
                                   fWorldLV, false, 0);

  auto* vis = new G4VisAttributes(G4Colour(0.45, 0.45, 0.50, 0.85));
  vis->SetForceSolid(true);
  fTungstenLV->SetVisAttributes(vis);

  G4cout << "  Tungsten:       ENABLED  "
         << fTungstenThicknessX0 << " X0 = " << tMM/CLHEP::mm << " mm"
         << "  (X0 = " << fTungstenX0/CLHEP::mm << " mm)" << G4endl;
  G4cout << "                  gap "  << fTungstenGap/CLHEP::mm << " mm"
         << ",  half-size " << halfXY/CLHEP::mm << " mm"
         << ",  front face z = " << GetUpstreamFaceZ()/CLHEP::mm << " mm"
         << G4endl;

  // The scoring plane is built only together with the tungsten.
  BuildScoringPlane(zc + tMM / 2.);
}

// ----------------------------------------------------------------
//  Thin scoring volume just behind the tungsten, read by
//  SipmBarScoringPlaneSD (multiplicity and x-y of crossing tracks).
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::BuildScoringPlane(G4double tungstenBackZ)
{
  const G4double halfXY = fHoneycombExtent + fTungstenMargin;  // same coverage as the plate
  const G4double halfZ  = 0.05 * CLHEP::mm;                    // thin - just needs to catch crossings
  const G4double gap    = 0.5  * CLHEP::mm;                    // clearance from the tungsten back face

  const G4double zc = tungstenBackZ + gap + halfZ;

  auto* box = new G4Box("ScoringPlaneSolid", halfXY, halfXY, halfZ);
  fScoringPlaneLV = new G4LogicalVolume(box, fWorldMat, "ScoringPlaneLV");

  fScoringPlanePV = new G4PVPlacement(nullptr, G4ThreeVector(0., 0., zc),
                                       fScoringPlaneLV, "ScoringPlane",
                                       fWorldLV, false, 0);

  auto* vis = new G4VisAttributes(G4Colour(1.0, 0.0, 0.0, 0.3));
  vis->SetForceWireframe(true);
  fScoringPlaneLV->SetVisAttributes(vis);

  G4cout << "  Scoring plane:  z = " << zc/CLHEP::mm << " mm"
         << "  (" << gap/CLHEP::mm << " mm past tungsten back face)" << G4endl;

  // Warn if the tungsten gap is too small for the scoring plane.
  if (zc + halfZ >= GetAssemblyFrontZ()) {
    G4cerr << "  WARNING: scoring plane may overlap the cell assembly -"
              " increase /sipm/tungsten/gap or check geometry overlaps."
           << G4endl;
  }
}

// ----------------------------------------------------------------
// Builds the geometry from the current settings (at /run/initialize).
G4VPhysicalVolume* SipmBarDetectorConstruction::Construct()
{
  RecomputeMapBinning();
  ComputeHoneycombOffsets();
  BuildOpticalProperties();   // after the PreInit /sipm/optics/ commands
  SipmPde::SetWindowCorrection(fPdeWindowCorr, fSipmWindowRIndex);
  BuildWorld();
  BuildPlanes();
  BuildTungsten();
  return fWorldPV;
}

// Attaches the sensitive detectors: SiPMs, photon map, scoring plane.
void SipmBarDetectorConstruction::ConstructSDandField()
{
  if (fSipmEnabled && fTotalSipms > 0) {
    // Socket mode: only the bottom face inside the active area detects.
    // Strip mode: the whole package, unless stripActiveSizeX/Y is set.
    auto* sipmSD = IsSocketActive()
        ? new SipmBarSiPMSD("SiPMSD", fTotalSipms, true,
                            0.5 * fSocketSipmThickness,
                            0.5 * fSocketActiveX, 0.5 * fSocketActiveY,
                            fPdeScale)
        : new SipmBarSiPMSD("SiPMSD", fTotalSipms, IsStripActiveAreaSet(),
                            0.5 * kSipmThickness,
                            0.5 * fStripActiveX, 0.5 * fStripActiveY,
                            fPdeScale);
    sipmSD->SetTiming(fDecayEnabled && fCascadeEmission, fCascadeTau,
                      fSptrSigma);
    G4SDManager::GetSDMpointer()->AddNewDetector(sipmSD);
    SetSensitiveDetector("SiPMLV", sipmSD, true);
  }

  if (fMapEnabled) {
    auto* mapSD = new SipmBarPhotonMapSD("PhotonMapSD", this);
    G4SDManager::GetSDMpointer()->AddNewDetector(mapSD);
    SetSensitiveDetector("ScintEJ200SkinLV", mapSD, true);
    SetSensitiveDetector("ScintEJ204SkinLV", mapSD, true);
  }

  // The scoring plane exists only with the tungsten.
  if (fTungstenEnabled) {
    auto* scoringSD = new SipmBarScoringPlaneSD("ScoringPlaneSD", this);
    G4SDManager::GetSDMpointer()->AddNewDetector(scoringSD);
    SetSensitiveDetector("ScoringPlaneLV", scoringSD);
  }
}