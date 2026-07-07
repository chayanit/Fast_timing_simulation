#include "SipmBarDetectorConstruction.hh"
#include "SipmBarDetectorMessenger.hh"
#include "SipmBarSiPMSD.hh"

#include <G4SubtractionSolid.hh>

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
#include <G4OpticalSurface.hh>
#include <G4PVPlacement.hh>
#include <G4SDManager.hh>
#include <G4PhysicalConstants.hh>
#include <G4SystemOfUnits.hh>
#include <G4VisAttributes.hh>

#include <cmath>
#include <string>
#include <algorithm>

namespace
{
constexpr G4double kHexSide           = 15.0 * CLHEP::mm;
constexpr G4double kHexapothem        = kHexSide * std::sqrt(3.) / 2. * CLHEP::mm;
constexpr G4double kSipmSide_x        = 4.2  * CLHEP::mm;
constexpr G4double kSipmSide_y        = 3.0  * CLHEP::mm;
constexpr G4double kSipmThickness     = 0.5  * CLHEP::mm;
constexpr G4int    kSipmsPerCell      = 8;
constexpr G4double kSipmGap           = 0.0 * CLHEP::mm;

// --------------------------------------------------------------------
//  Shared 5-point energy grid for ALL optical properties
// --------------------------------------------------------------------
// Every material & surface must use the same energies so Geant4's
// interpolation is consistent across boundaries.
//   2.00 eV → 620 nm  (red tail)
//   2.50 eV → 496 nm
//   2.90 eV → 427 nm  (EJ-200/204 emission peak)
//   3.10 eV → 400 nm
//   3.40 eV → 365 nm  (UV cutoff)
constexpr G4int kNOpt = 5;

}  // namespace

// ----------------------------------------------------------------
G4int SipmBarDetectorConstruction::CellCount(G4int R)
{
  return 1 + 3 * R * (R + 1);
}

// ----------------------------------------------------------------
SipmBarDetectorConstruction::SipmBarDetectorConstruction()
{
  fMessenger    = new SipmBarDetectorMessenger(this);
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

  DefineMaterials();
  AssignSurfaceProperties();
  ComputeHoneycombOffsets();
}

SipmBarDetectorConstruction::~SipmBarDetectorConstruction()
{
  delete fMessenger;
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

  // Center-to-center spacing: 2 × apothem + 8 mm clearance for wrapping
  // and the SiPM strip on top.
  const G4double d = kHexapothem * std::sqrt(3.) + 8.0 * CLHEP::mm;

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
  fTotalSipms    = fCellsPerPlane * fNumPlanes * kSipmsPerCell;

  G4double maxR = 0.;
  for (const auto& off : fCellOffsets) {
    G4double dist = std::sqrt(off.x()*off.x() + off.y()*off.y());
    if (dist > maxR) maxR = dist;
  }
  fHoneycombExtent = maxR + kHexapothem;
}

// ----------------------------------------------------------------
//  Materials
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::DefineMaterials()
{
  auto* nist = G4NistManager::Instance();
  auto* elH  = nist->FindOrBuildElement("H");
  auto* elC  = nist->FindOrBuildElement("C");

  // --------------------------------------------------------------
  //  Shared 5-point energy grid. All materials below use this same
  //  grid so Geant4's interpolation is consistent at every boundary.
  // --------------------------------------------------------------
  G4double photonEnergies[kNOpt] = {
    2.00 * CLHEP::eV,   // 620 nm (red tail)
    2.50 * CLHEP::eV,   // 496 nm
    2.90 * CLHEP::eV,   // 427 nm (emission peak)
    3.10 * CLHEP::eV,   // 400 nm
    3.40 * CLHEP::eV    // 365 nm (UV cutoff)
  };

  // --------------------------------------------------------------
  //  Air
  // --------------------------------------------------------------
  fWorldMat = nist->FindOrBuildMaterial("G4_AIR");
  {
    auto* mpt = new G4MaterialPropertiesTable();
    G4double rindex[kNOpt] = {1.00029, 1.00029, 1.00029, 1.00029, 1.00029};
    mpt->AddProperty("RINDEX", photonEnergies, rindex, kNOpt, true, true);
    fWorldMat->SetMaterialPropertiesTable(mpt);
  }

  // --------------------------------------------------------------
  //  EJ-200 (PVT, ρ = 1.023 g/cm³, ~10 000 photons/MeV)
  // -------------------------------------------------------------- 
  fEJ200 = new G4Material("EJ200", 1.023*CLHEP::g/CLHEP::cm3, 2);
  fEJ200->AddElement(elH, 8.5*CLHEP::perCent);
  fEJ200->AddElement(elC, 91.5*CLHEP::perCent);
  {
    auto* mpt = new G4MaterialPropertiesTable();

    // Refractive index (flat across visible for PVT)
    G4double rindex[kNOpt]    = {1.58, 1.58, 1.58, 1.58, 1.58};

    // Bulk absorption length from Eljen datasheet (~3.8 m)
    G4double absLength[kNOpt] = {3.8*CLHEP::m, 3.8*CLHEP::m, 3.8*CLHEP::m,
                                 3.8*CLHEP::m, 3.8*CLHEP::m};

    // Rayleigh scattering length. Setting this finite breaks "perfect
    // guiding" via TIR and produces realistic attenuation along the bar.
    G4double rayleigh[kNOpt]  = {1.5*CLHEP::m, 1.5*CLHEP::m, 1.5*CLHEP::m,
                                 1.5*CLHEP::m, 1.5*CLHEP::m};

    // Emission spectrum: sharp peak near 427 nm with fast UV fall off.
    // Values are relative intensities (Geant4 normalizes internally).
    // 620nm, 496nm, 427nm (peak), 400nm, 365nm
    G4double emission[kNOpt]  = {0.05, 0.50, 1.00, 0.30, 0.02};

    mpt->AddProperty("RINDEX",                  photonEnergies, rindex,    kNOpt, true, true);
    mpt->AddProperty("ABSLENGTH",               photonEnergies, absLength, kNOpt, true, true);
    mpt->AddProperty("RAYLEIGH",                photonEnergies, rayleigh,  kNOpt, true, true);
    mpt->AddProperty("SCINTILLATIONCOMPONENT1", photonEnergies, emission,  kNOpt, true, true);

    mpt->AddConstProperty("SCINTILLATIONYIELD",          10000./CLHEP::MeV);
    mpt->AddConstProperty("RESOLUTIONSCALE",             1.0);
    mpt->AddConstProperty("SCINTILLATIONTIMECONSTANT1",  2.1*CLHEP::ns);
    mpt->AddConstProperty("SCINTILLATIONRISETIME1",      0.9*CLHEP::ns);  // EJ-200 spec
    mpt->AddConstProperty("SCINTILLATIONYIELD1",         1.0);
    fEJ200->SetMaterialPropertiesTable(mpt);
  }

  // --------------------------------------------------------------
  //  EJ-204 (PVT, same density, ~10 400 photons/MeV, faster decay)
  // --------------------------------------------------------------
  fEJ204 = new G4Material("EJ204", 1.023*CLHEP::g/CLHEP::cm3, 2);
  fEJ204->AddElement(elH, 8.5*CLHEP::perCent);
  fEJ204->AddElement(elC, 91.5*CLHEP::perCent);
  {
    auto* mpt = new G4MaterialPropertiesTable();

    G4double rindex[kNOpt]    = {1.58, 1.58, 1.58, 1.58, 1.58};

    // EJ-204 has shorter bulk attenuation length (~1.6 m)
    G4double absLength[kNOpt] = {1.6*CLHEP::m, 1.6*CLHEP::m, 1.6*CLHEP::m,
                                 1.6*CLHEP::m, 1.6*CLHEP::m};

    G4double rayleigh[kNOpt]  = {1.5*CLHEP::m, 1.5*CLHEP::m, 1.5*CLHEP::m,
                                 1.5*CLHEP::m, 1.5*CLHEP::m};

    // EJ-204 emission peaks slightly bluer (~408 nm) than EJ-200 (~425 nm).
    // These values approximate that shift.
    G4double emission[kNOpt]  = {0.02, 0.30, 0.90, 1.00, 0.10};

    mpt->AddProperty("RINDEX",                  photonEnergies, rindex,    kNOpt, true, true);
    mpt->AddProperty("ABSLENGTH",               photonEnergies, absLength, kNOpt, true, true);
    mpt->AddProperty("RAYLEIGH",                photonEnergies, rayleigh,  kNOpt, true, true);
    mpt->AddProperty("SCINTILLATIONCOMPONENT1", photonEnergies, emission,  kNOpt, true, true);

    mpt->AddConstProperty("SCINTILLATIONYIELD",          10400./CLHEP::MeV);
    mpt->AddConstProperty("RESOLUTIONSCALE",             1.0);
    mpt->AddConstProperty("SCINTILLATIONTIMECONSTANT1",  1.8*CLHEP::ns);
    mpt->AddConstProperty("SCINTILLATIONRISETIME1",      0.7*CLHEP::ns);  // EJ-204 spec
    mpt->AddConstProperty("SCINTILLATIONYIELD1",         1.0);
    fEJ204->SetMaterialPropertiesTable(mpt);
  }

  // --------------------------------------------------------------
  //  SiPM (silicon)
  // --------------------------------------------------------------
  fSipmMat = nist->FindOrBuildMaterial("G4_Si");
  {
    auto* mpt = new G4MaterialPropertiesTable();
    G4double rindex[kNOpt]     = {1.55, 1.55, 1.55, 1.55, 1.55};
    // NOTE: EFFICIENCY on a dielectric_dielectric surface is not consulted
    // by Geant4's boundary process. The real PDE is applied in
    // SipmBarSiPMSD::ProcessHits via the InterpPde() table. Kept here
    // for reference only; it has no effect on current physics.
    //   620nm, 496nm, 427nm, 400nm, 365nm
    G4double efficiency[kNOpt] = {0.05, 0.25, 0.40, 0.30, 0.08};
    mpt->AddProperty("RINDEX",     photonEnergies, rindex,     kNOpt, true, true);
    mpt->AddProperty("EFFICIENCY", photonEnergies, efficiency, kNOpt, true, true);
    fSipmMat->SetMaterialPropertiesTable(mpt);
  }

  // --------------------------------------------------------------
  //  Tungsten converter (upstream absorber)
  // --------------------------------------------------------------
  // Pure absorber: no optical MPT is attached. Optical photons are only
  // ever produced inside the scintillator (downstream of the plate), so the
  // tungsten never needs RINDEX/scintillation properties. EM-shower
  // secondaries (gamma / e+ / e-) are handled by FTFP_BERT as usual.
  fTungstenMat = nist->FindOrBuildMaterial("G4_W");
}

// ----------------------------------------------------------------
//  Optical surfaces
// ----------------------------------------------------------------
void SipmBarDetectorConstruction::AssignSurfaceProperties()
{
  // Same 5-point energy grid as in DefineMaterials()
  G4double photonEnergies[kNOpt] = {
    2.00 * CLHEP::eV,
    2.50 * CLHEP::eV,
    2.90 * CLHEP::eV,
    3.10 * CLHEP::eV,
    3.40 * CLHEP::eV
  };

  // --------------------------------------------------------------
  //  Scintillator wrap (dielectric-dielectric with rough paint)
  // --------------------------------------------------------------
  fScintWrapSurface = new G4OpticalSurface("ScintWrapSurface");
  fScintWrapSurface->SetType(dielectric_dielectric);
  fScintWrapSurface->SetModel(unified);
  fScintWrapSurface->SetFinish(groundfrontpainted);
  fScintWrapSurface->SetSigmaAlpha(0.3);
  {
    auto* t = new G4MaterialPropertiesTable();
    G4double reflectivity[kNOpt] = {0.98, 0.98, 0.98, 0.98, 0.98};
    G4double efficiency[kNOpt]   = {0.0,  0.0,  0.0,  0.0,  0.0};
    t->AddProperty("REFLECTIVITY", photonEnergies, reflectivity, kNOpt, true, true);
    t->AddProperty("EFFICIENCY",   photonEnergies, efficiency,   kNOpt, true, true);
    fScintWrapSurface->SetMaterialPropertiesTable(t);
  }

  // --------------------------------------------------------------
  //  White teflon for side faces (~99% diffuse reflector)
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
  //  Top-face mirror (80% polished specular reflector)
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
// ----------------------------------------------------------------
//  Build a single scintillator cell with proper light containment:
//    - sides:  Teflon wrap (~99% diffuse reflective)
//    - top:    Mirror plate (~80% reflective) with SiPM strip cutout
//    - bottom: Mirror plate (~80% reflective)
//
//  Geometry layout (z direction, local to scintillator):
//
//     z = +halfThickness + mirrorThickness ─── top of mirror plate
//     z = +halfThickness                   ─── top of scintillator
//     z = -halfThickness                   ─── bottom of scintillator
//     z = -halfThickness - mirrorThickness ─── bottom of mirror plate
//
//  All these volumes (scint, mirrors, teflon) are placed individually
//  in the World by BuildPlanes(), grouped as a "cell assembly" via the
//  cellPos translation.
// ----------------------------------------------------------------
G4LogicalVolume* SipmBarDetectorConstruction::MakeScintillatorLV(
  const G4String& name, G4Material* scintMat)
{
  // Just build the scintillator itself.  No skin surface — the
  // surrounding wrap/mirror/SiPM volumes carry their own border surfaces.
  G4double zPlanes[] = {-fHexThickness/2., fHexThickness/2.};
  G4double rInner[]  = {0., 0.};
  G4double rOuter[]  = {kHexapothem, kHexapothem};

  auto* hexSolid = new G4Polyhedra(name, 0., 360.*CLHEP::deg, 6, 2,
                                    zPlanes, rInner, rOuter);
  auto* scintLV = new G4LogicalVolume(hexSolid, scintMat, name + "LV");

  G4Colour col = (scintMat == fEJ200)  ? G4Colour(0.1,0.7,0.1,0.3)
                                       : G4Colour(0.0,0.5,1.0,1.0);
  auto* scintVis = new G4VisAttributes(col);
  scintVis->SetForceSolid(true);
  scintLV->SetVisAttributes(scintVis);

  return scintLV;
}

// ----------------------------------------------------------------
void SipmBarDetectorConstruction::BuildPlanes()
{
  fScintLV_EJ200 = MakeScintillatorLV("ScintEJ200", fEJ200);
  fScintLV_EJ204 = MakeScintillatorLV("ScintEJ204", fEJ204);

  // ---- shared SiPM logical volume ----
  const G4double sensorHalf_x = kSipmSide_x / 2.;
  const G4double sensorHalf_y = kSipmSide_y / 2.;
  auto* sipmBox = new G4Box("SiPM", sensorHalf_x, sensorHalf_y, kSipmThickness/2.);
  fSipmLV = new G4LogicalVolume(sipmBox, fSipmMat, "SiPMLV");
  auto* sipmVis = new G4VisAttributes(G4Colour(0.8,0.2,0.2,0.7));
  sipmVis->SetForceSolid(true);
  fSipmLV->SetVisAttributes(sipmVis);

  // ---- shared mirror solid: hex with SiPM strip cutout (top mirror) ----
  const G4double mirrorThickness = fMirrorThickness;
  const G4double stripHalfX = kSipmSide_x / 2. + 0.1 * CLHEP::mm;
  const G4double stripHalfY = (kSipmsPerCell * kSipmSide_y
                              + (kSipmsPerCell - 1) * kSipmGap) / 2.
                              + 0.1 * CLHEP::mm;

  G4double mzPlanes[] = {-mirrorThickness/2., mirrorThickness/2.};
  G4double mrInner[]  = {0., 0.};
  G4double mrOuter[]  = {kHexapothem, kHexapothem};
  auto* mirrorHex = new G4Polyhedra("MirrorHex", 0., 360.*CLHEP::deg, 6, 2,
                                     mzPlanes, mrInner, mrOuter);

  auto* stripBox = new G4Box("MirrorStripCut",
                              stripHalfX, stripHalfY, mirrorThickness);
  auto* topMirrorSolid = new G4SubtractionSolid("TopMirrorSolid",
                                                 mirrorHex, stripBox,
                                                 nullptr, G4ThreeVector(0,0,0));
  auto* topMirrorLV = new G4LogicalVolume(topMirrorSolid, fWorldMat,
                                           "TopMirrorLV");
  auto* mirrorVis = new G4VisAttributes(G4Colour(0.8, 0.8, 0.8, 0.5));
  mirrorVis->SetForceSolid(true);
  topMirrorLV->SetVisAttributes(mirrorVis);

  // ---- bottom mirror: full hexagon (no cutout) ----
  auto* botMirrorLV = new G4LogicalVolume(mirrorHex, fWorldMat,
                                           "BotMirrorLV");
  botMirrorLV->SetVisAttributes(mirrorVis);

  // ---- Teflon side wrap: hex tube around scintillator sides ----
  // A 10 micrometer AIR GAP separates the scintillator from the teflon. The
  // inner radius is therefore hexSide + airGap (not hexSide). The gap
  // lets photons undergo total internal reflection at the
  // scintillator->air boundary before they ever reach the reflector.
  //   inner radius = hexSide + airGap
  //   outer radius = hexSide + airGap + wrap
  const G4double airGap        = 10 * CLHEP::um;   // or 10 * CLHEP::micrometer // scintillator <-> teflon
  const G4double wrapThickness = 0.5 * CLHEP::mm;

  // G4double tzPlanes[] = {-fHexThickness/2., fHexThickness/2.};
  // G4double trInner[]  = {kHexapothem,                  kHexapothem};
  // G4double trOuter[]  = {kHexapothem + wrapThickness,  kHexapothem + wrapThickness};

  G4double tzPlanes[] = {-fHexThickness/2., fHexThickness/2.};

  G4double trInner[]  = {kHexapothem + airGap,
                         kHexapothem + airGap};

  G4double trOuter[]  = {kHexapothem + airGap + wrapThickness,
                         kHexapothem + airGap + wrapThickness};

  auto* teflonSolid = new G4Polyhedra("TeflonWrap", 0., 360.*CLHEP::deg, 6, 2,
                                       tzPlanes, trInner, trOuter);
  auto* teflonLV = new G4LogicalVolume(teflonSolid, fWorldMat, "TeflonLV");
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

  // SiPM sits in the mirror cutout slot, with its bottom face TOUCHING
  // the scintillator's top face. This is essential — the border surface
  // scintPV → sipmPV only fires when the photon goes directly from the
  // scintillator into the SiPM in a single boundary crossing, which
  // requires their faces to be in contact.
  //
  //   scint top face: z = +halfThick                      (= 5.0 mm local)
  //   SiPM bottom face: z = +halfThick                    (touching!)
  //   SiPM top face:    z = +halfThick + kSipmThickness   (= 5.5 mm local)
  //   Mirror top face:  z = +halfThick + mirrorThickness  (= 5.1 mm local)
  //
  // The SiPM (0.5 mm thick) is taller than the mirror (0.1 mm), so the
  // upper part of the SiPM sticks out above the mirror — that's fine,
  // it just sits in air, and physical mirrors in real detectors also
  // have SiPMs poking through.
  const G4double sipmZOffset = fHexThickness/2. + kSipmThickness/2.;

  // mirror Z positions relative to scintillator center
  const G4double topMirrorZ = fHexThickness/2. + mirrorThickness/2.;
  const G4double botMirrorZ = -fHexThickness/2. - mirrorThickness/2.;

  for (G4int p = 0; p < fNumPlanes; ++p)
  {
    const G4double planeZ = p * fPlaneSpacing;
    const ScintType type  = fPlaneTypes[p];
    auto* scintLV = (type == kEJ200) ? fScintLV_EJ200 : fScintLV_EJ204;

    for (G4int c = 0; c < fCellsPerPlane; ++c)
    {
      const G4int idx = p * fCellsPerPlane + c;
      const auto tag  = "P" + std::to_string(p) + "C" + std::to_string(c);
      const auto& off = fCellOffsets[c];

      const G4ThreeVector cellPos(off.x(), off.y(), planeZ);

      // (1) Scintillator
      auto* scintPV = new G4PVPlacement(nullptr, cellPos, scintLV,
                                         "Scint_" + tag, fWorldLV, false, idx);
      fScintPVs[idx] = scintPV;

      // (2) Top mirror plate (with SiPM strip cutout)
      auto* topMirrorPV = new G4PVPlacement(nullptr,
        cellPos + G4ThreeVector(0, 0, topMirrorZ),
        topMirrorLV, "TopMirror_" + tag, fWorldLV, false, idx);

      new G4LogicalBorderSurface("ScintToTopMirror_" + tag,
                                  scintPV, topMirrorPV, fTopMirrorSurface);

      // (3) Bottom mirror plate (full hex, no cutout)
      auto* botMirrorPV = new G4PVPlacement(nullptr,
        cellPos + G4ThreeVector(0, 0, botMirrorZ),
        botMirrorLV, "BotMirror_" + tag, fWorldLV, false, idx);

      new G4LogicalBorderSurface("ScintToBotMirror_" + tag,
                                  scintPV, botMirrorPV, fTopMirrorSurface);

      // (4) Teflon wrap on side faces

      // auto* teflonPV = new G4PVPlacement(nullptr, cellPos,
      //   teflonLV, "Teflon_" + tag, fWorldLV, false, idx);

      // new G4LogicalBorderSurface("ScintToTeflon_" + tag,
      //                             scintPV, teflonPV, fTeflonSurface);

      //     scintillator by the 10 micrometer air gap.
      auto* teflonPV = new G4PVPlacement(nullptr, cellPos, 
                                         teflonLV, "Teflon_" + tag, 
                                         fWorldLV, false, idx);

      // The air gap is World material, so the reflecting boundary is
      // fWorldPV -> teflonPV (not scintPV -> teflonPV). Photons first
      // hit the scint->air boundary, where TIR / Fresnel is handled
      // automatically from the RINDEX mismatch (1.58 vs 1.0003); any
      // that transmit cross the gap and reflect off the teflon here.
      new G4LogicalBorderSurface("AirToTeflon_" + tag,
                                  fWorldPV, teflonPV, 
                                  fTeflonSurface);

      // (5) SiPM array on top of mirror, in the cutout slot
      for (G4int s = 0; s < kSipmsPerCell; ++s) {
        const G4int sipmIdx = idx * kSipmsPerCell + s;
        const auto sipmTag  = tag + "S" + std::to_string(s);
        const G4double yPos = off.y() + firstY + s * pitch;

        const G4ThreeVector sipmPos(off.x(), yPos, planeZ + sipmZOffset);
        auto* sipmPV = new G4PVPlacement(nullptr, sipmPos, fSipmLV,
                                          "SiPM_" + sipmTag, fWorldLV,
                                          false, sipmIdx);
        fSipmPVs[sipmIdx]       = sipmPV;
        fSipmPositions[sipmIdx] = sipmPos;

        // Border surface scint → SiPM (photons going up through the
        // mirror cutout into the SiPM)
        new G4LogicalBorderSurface("ScintToSiPM_" + sipmTag,
                                    scintPV, sipmPV, fScintToSipmSurface);
      }
    }
  }

  G4cout << "\n=== SipmBarDetector Configuration ===" << G4endl;
  G4cout << "  Planes:         " << fNumPlanes << G4endl;
  G4cout << "  Rings:          " << fNumRings
         << " (" << fCellsPerPlane << " cells/plane)" << G4endl;
  G4cout << "  SiPMs/cell:     " << kSipmsPerCell << G4endl;
  G4cout << "  Total SiPMs:    " << fTotalSipms << G4endl;
  G4cout << "  Hex thickness:  " << fHexThickness/CLHEP::mm << " mm" << G4endl;
  G4cout << "  Plane spacing:  " << fPlaneSpacing/CLHEP::mm << " mm" << G4endl;
  G4cout << "  Optical grid:   " << kNOpt << " points (2.0-3.4 eV / 365-620 nm)" << G4endl;
  for (G4int p = 0; p < fNumPlanes; ++p)
    G4cout << "  Plane " << p << ":  "
           << (fPlaneTypes[p]==kEJ200 ? "EJ-200" : "EJ-204")
           << "  z=" << p*fPlaneSpacing/CLHEP::mm << " mm" << G4endl;
  G4cout << "====================================\n" << G4endl;
}

// ----------------------------------------------------------------
//  Tungsten converter plate, placed upstream of the first cell plane.
//
//  Geometry (z, world frame; beam travels +z):
//    plate front face : GetUpstreamFaceZ()      (beam meets this first)
//    plate back face  : assemblyFront - gap
//    assembly front   : GetAssemblyFrontZ()     (cell bottom mirror)
//
//  Transverse size auto-scales with the honeycomb: half-size =
//  honeycombExtent + margin, so a 1-cell, 7-cell (test beam) or larger
//  array is always fully covered.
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
}

// ----------------------------------------------------------------
G4VPhysicalVolume* SipmBarDetectorConstruction::Construct()
{
  ComputeHoneycombOffsets();
  BuildWorld();
  BuildPlanes();
  BuildTungsten();
  return fWorldPV;
}

void SipmBarDetectorConstruction::ConstructSDandField()
{
  auto* sipmSD = new SipmBarSiPMSD("SiPMSD", fTotalSipms);
  G4SDManager::GetSDMpointer()->AddNewDetector(sipmSD);
  SetSensitiveDetector("SiPMLV", sipmSD, true);
}