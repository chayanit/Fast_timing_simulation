#pragma once

#include <G4ThreeVector.hh>
#include <G4VUserPrimaryGeneratorAction.hh>

#include <vector>
#include <utility>

class G4ParticleGun;
class SipmBarDetectorConstruction;
class SipmBarPrimaryGeneratorMessenger;

// Particle gun along +z starting in front of the detector. The impact
// point is fixed, random over the beam spot, or scanned on a grid.
class SipmBarPrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction
{
 public:
  enum Mode  { kFixed = 0, kRandom = 1, kGrid = 2 };
  enum Scope { kSingleCell = 0, kAllCells = 1 };
  enum SpotShape { kSpotFull = 0, kSpotDisk = 1 };

  explicit SipmBarPrimaryGeneratorAction(
    SipmBarDetectorConstruction* detector);
  ~SipmBarPrimaryGeneratorAction() override;

  void GeneratePrimaries(G4Event* event) override;

  void SetImpactPoint(G4double x, G4double y);
  const G4ThreeVector& GetImpactPoint() const { return fImpactPoint; }
  G4double GetStartZ() const { return fStartZ; }

  // All (x, y) fired in the current event (all at t = 0).
  const std::vector<std::pair<G4double, G4double>>& GetVertexPoints() const
    { return fVertexPoints; }
  G4int GetVertexCount() const { return (G4int)fVertexPoints.size(); }

  // Mode control
  void SetMode(Mode m)            { fMode = m; }
  Mode GetMode() const            { return fMode; }

  // Random-mode beam-spot control
  void      SetSpotShape(SpotShape s) { fSpotShape = s; }
  SpotShape GetSpotShape() const      { return fSpotShape; }
  void      SetSpotRadius(G4double r)  { fSpotRadius = r; }
  G4double  GetSpotRadius() const      { return fSpotRadius; }

  // Grid scan parameters
  void SetEventsPerCell(G4int n)  { fEventsPerCell = n; }
  void SetGridStep(G4double s)    { fGridStep = s; fGridBuilt = false; }
  void SetGridScope(Scope s)      { fGridScope = s; fGridBuilt = false; }
  // Grid points fired in the same event: 1 (default), N, or 0 = all.
  void  SetVerticesPerEvent(G4int n) { fVerticesPerEvent = n; }
  G4int GetVerticesPerEvent() const  { return fVerticesPerEvent; }

  G4int GetGridCellID() const     { return fCurrentGridID; }
  G4int GetTotalGridCells() const { return (G4int)fGridCells.size(); }

 private:
  void BuildGridCells();
  bool InsideHex(G4double x, G4double y, G4double apothem) const;

  SipmBarDetectorConstruction* fDetector;
  G4ParticleGun* fParticleGun;
  SipmBarPrimaryGeneratorMessenger* fMessenger;
  G4ThreeVector fImpactPoint;
  G4double fStartZ;

  // Mode
  Mode fMode = kFixed;

  // Random-mode beam spot
  SpotShape fSpotShape  = kSpotFull;
  G4double  fSpotRadius = 8.0;   // mm, for kSpotDisk

  // Grid scan parameters
  Scope    fGridScope      = kSingleCell;
  G4double fGridStep        = 5.0;
  G4int    fEventsPerCell   = 100;
  G4int    fEventCounter    = 0;
  G4int    fCurrentGridIdx  = 0;
  G4int    fCurrentGridID   = -1;
  G4bool   fGridBuilt       = false;
  G4int    fVerticesPerEvent = 1;
  G4bool   fWarnedVertexCount = false;

  std::vector<std::pair<G4double, G4double>> fGridCells;
  std::vector<std::pair<G4double, G4double>> fVertexPoints;
};