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

  G4double GetScintHalfLengthZ() const { return fHexThickness / 2.; }
  G4double GetScintHalfLengthX() const { return fHoneycombExtent; }
  G4double GetScintHalfLengthY() const { return fHoneycombExtent; }
  G4double GetFirstPlaneZ()      const { return 0.; }
  G4int    GetSipmCount()        const { return fTotalSipms; }
  G4int    GetNumPlanes()        const { return fNumPlanes; }
  G4int    GetNumRings()         const { return fNumRings; }
  G4int    GetCellsPerPlane()    const { return fCellsPerPlane; }
  G4double GetPlaneSpacing()     const { return fPlaneSpacing; }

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

  SipmBarDetectorMessenger* fMessenger = nullptr;

  G4int    fNumPlanes    = 3;
  G4int    fNumRings     = 1;
  G4double fPlaneSpacing = 50.0;
  G4double fHexThickness = 10.0;
  std::vector<ScintType> fPlaneTypes;

  G4int    fCellsPerPlane   = 7;
  G4int    fTotalSipms      = 168;
  G4double fHoneycombExtent = 0.;
  std::vector<G4ThreeVector> fCellOffsets;
  std::vector<G4ThreeVector> fSipmPositions;

  G4Material* fWorldMat = nullptr;
  G4Material* fEJ200    = nullptr;
  G4Material* fEJ204    = nullptr;
  G4Material* fSipmMat  = nullptr;

  G4LogicalVolume* fWorldLV       = nullptr;
  G4LogicalVolume* fSipmLV        = nullptr;
  G4LogicalVolume* fScintLV_EJ200 = nullptr;
  G4LogicalVolume* fScintLV_EJ204 = nullptr;

  G4VPhysicalVolume* fWorldPV         = nullptr;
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