#pragma once
#include <globals.hh>
#include <G4LogicalVolume.hh>
#include <G4ThreeVector.hh>
#include <G4VUserDetectorConstruction.hh>
#include <vector>

class G4Material;
class G4OpticalSurface;
class G4VPhysicalVolume;
class SipmBarDetectorMessenger;

class SipmBarDetectorConstruction : public G4VUserDetectorConstruction
{
public:
  SipmBarDetectorConstruction();
  ~SipmBarDetectorConstruction() override;
  G4VPhysicalVolume* Construct() override;
  void ConstructSDandField() override;

  void SetNumPlanes(G4int n);
  void SetNumRings(G4int r);
  void SetPlaneSpacing(G4double s);
  void SetHexThickness(G4double t);
  void SetPlaneType(G4int planeIdx, const G4String& type);

  // ---- Tungsten converter (upstream absorber) ----------------------------
  // All are PreInit-only (geometry is rebuilt at /run/initialize).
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

  G4double GetAssemblyFrontZ() const
    { return GetFirstPlaneZ() - GetScintHalfLengthZ() - fMirrorThickness; }

  // generator starts the beam 1 mm in front of this.
  G4double GetUpstreamFaceZ() const
    { return fTungstenEnabled
           ? GetAssemblyFrontZ() - fTungstenGap - GetTungstenThicknessMM()
           : GetAssemblyFrontZ(); }

  const std::vector<G4ThreeVector>& GetSipmPositions() const
    { return fSipmPositions; }

  // Cell-center positions in the X-Y plane. Used by the primary gun
  // to scan a grid across every cell, not just the central one.
  const std::vector<G4ThreeVector>& GetCellOffsets() const
    { return fCellOffsets; }

  enum ScintType { kEJ200 = 0, kEJ204 = 1 };
  static G4int CellCount(G4int rings);

private:
  void DefineMaterials();
  void AssignSurfaceProperties();
  void BuildWorld();
  G4LogicalVolume* MakeScintillatorLV(const G4String& name, G4Material* scintMat);
  void ComputeHoneycombOffsets();
  void BuildPlanes();
  void BuildTungsten();

  SipmBarDetectorMessenger* fMessenger = nullptr;

  G4int    fNumPlanes    = 3;
  G4int    fNumRings     = 1;
  G4double fPlaneSpacing = 50.0;
  G4double fHexThickness = 10.0;
  std::vector<ScintType> fPlaneTypes;

  G4double fMirrorThickness = 0.1;   // mm (mm == 1 internally)

  // ---- Tungsten converter parameters -------------------------------------
  G4bool   fTungstenEnabled     = false;
  G4double fTungstenThicknessX0 = 1.0;    // thickness in radiation lengths
  G4double fTungstenX0          = 3.5;    // mm per X0 for tungsten (~3.5 mm)
  G4double fTungstenGap         = 2.0;    // mm, plate back face -> cell front
  G4double fTungstenMargin      = 10.0;   // mm, transverse margin beyond honeycomb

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

  G4LogicalVolume* fWorldLV       = nullptr;
  G4LogicalVolume* fSipmLV        = nullptr;
  G4LogicalVolume* fScintLV_EJ200 = nullptr;
  G4LogicalVolume* fScintLV_EJ204 = nullptr;
  G4LogicalVolume* fTungstenLV    = nullptr;

  G4VPhysicalVolume* fWorldPV         = nullptr;
  G4VPhysicalVolume* fTungstenPV      = nullptr;
  // G4VPhysicalVolume* fConePV_EJ200    = nullptr;
  // G4VPhysicalVolume* fConePV_EJ204    = nullptr;
  G4VPhysicalVolume* fMirrorPV_EJ200  = nullptr;
  G4VPhysicalVolume* fMirrorPV_EJ204  = nullptr;
  std::vector<G4VPhysicalVolume*> fScintPVs;
  std::vector<G4VPhysicalVolume*> fSipmPVs;

  G4OpticalSurface* fScintWrapSurface   = nullptr;
  G4OpticalSurface* fScintToSipmSurface = nullptr;
  // G4OpticalSurface* fConeMylarSurface   = nullptr;
  G4OpticalSurface* fTeflonSurface      = nullptr;
  G4OpticalSurface* fTopMirrorSurface   = nullptr;
};