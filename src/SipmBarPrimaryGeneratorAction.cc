#include "SipmBarPrimaryGeneratorAction.hh"

#include "SipmBarDetectorConstruction.hh"
#include "SipmBarPrimaryGeneratorMessenger.hh"

#include <G4Event.hh>
#include <G4MuonPlus.hh>
#include <G4ParticleGun.hh>
#include <G4ParticleTable.hh>
#include <G4SystemOfUnits.hh>
#include <G4PhysicalConstants.hh>
#include <G4Threading.hh>
#include <G4RunManager.hh>
#include <Randomize.hh>

#include <algorithm>
#include <cmath>

namespace {
// MUST match kHexSide in SipmBarDetectorConstruction.cc. The hexagon's
// long (vertex-to-vertex) diagonal is 2*kHexSide = 30 mm; flat-to-flat
// is kHexSide*sqrt(3) = 25.98 mm. If this disagrees with the detector,
// the gun fires muons outside the scintillator (stuck-track warnings).
constexpr G4double kHexSide = 15.0 * CLHEP::mm;
}

// ---------------------------------------------------------------
SipmBarPrimaryGeneratorAction::SipmBarPrimaryGeneratorAction(
  SipmBarDetectorConstruction* detector)
  : G4VUserPrimaryGeneratorAction(),
    fDetector(detector),
    fParticleGun(new G4ParticleGun(1)),
    fMessenger(new SipmBarPrimaryGeneratorMessenger(this)),
    fImpactPoint(0., 0., 0.)
{
  auto* muPlus = G4ParticleTable::GetParticleTable()->FindParticle("mu+");
  fParticleGun->SetParticleDefinition(muPlus);
  fParticleGun->SetParticleEnergy(150. * CLHEP::GeV);
  fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., 1.));

  SetImpactPoint(0., 0.);
  // Start 1 mm in front of the most-upstream face the beam meets: the
  // tungsten plate front if the converter is enabled, otherwise the cell
  // assembly front. GetUpstreamFaceZ() encapsulates that choice.
  fStartZ = detector->GetUpstreamFaceZ() - 1.0 * CLHEP::mm;
  fParticleGun->SetParticlePosition(G4ThreeVector(0., 0., fStartZ));
}

SipmBarPrimaryGeneratorAction::~SipmBarPrimaryGeneratorAction()
{
  delete fParticleGun;
  delete fMessenger;
}

void SipmBarPrimaryGeneratorAction::SetImpactPoint(G4double x, G4double y)
{
  const G4double maxX = fDetector->GetScintHalfLengthX() - 0.5 * CLHEP::mm;
  const G4double maxY = fDetector->GetScintHalfLengthY() - 0.5 * CLHEP::mm;
  fImpactPoint.setX(std::clamp(x, -maxX, maxX));
  fImpactPoint.setY(std::clamp(y, -maxY, maxY));
}

bool SipmBarPrimaryGeneratorAction::InsideHex(G4double x, G4double y,
                                               G4double apothem) const
{
  return std::abs(y) <= apothem &&
         std::abs(x) * std::sqrt(3.) / 2. + std::abs(y) / 2. <= apothem;
}

// ---------------------------------------------------------------
//  Build list of valid grid cell centers inside hexagon(s).
//
//  Two scopes (controlled by fGridScope):
//    kSingleCell : scan only the central hexagon (centered grid;
//                  the exact point count depends on kHexSide and the
//                  grid step — it is printed in the startup banner)
//    kAllCells   : scan every hexagon in the honeycomb
//                  (e.g., 7 hexes × 97 = 679 grid points for 1-ring
//                          19 hexes × 97 = 1843     for 2-rings)
//
//  This is a SHARED list — every thread builds the same list, and
//  thread safety is achieved by using the global event ID to look
//  up which grid point to fire at.
// ---------------------------------------------------------------
void SipmBarPrimaryGeneratorAction::BuildGridCells()
{
  fGridCells.clear();
  const G4double apothem = kHexSide * std::sqrt(3.) / 2.;

  // List of hex-center offsets to scan
  std::vector<std::pair<G4double, G4double>> hexCenters;
  if (fGridScope == kSingleCell) {
    hexCenters.push_back({0., 0.});
  } else {
    // kAllCells: pull cell centers from the detector. This automatically
    // matches whatever ring count the detector was configured for.
    const auto& offsets = fDetector->GetCellOffsets();
    for (const auto& off : offsets) {
      hexCenters.push_back({off.x(), off.y()});
    }
  }

  // For each hexagon center, walk a grid inside it.
  //
  // The grid is CENTERED on the cell (symmetric about x=0 and y=0)
  // instead of anchored at the bottom/left edge. Anchoring at -apothem
  // put the bottom row exactly on the hexagon rim (|y| == apothem),
  // which is a floating-point knife-edge: depending on rounding it was
  // sometimes kept and sometimes dropped, giving an asymmetric 25-vs-26
  // point count. Centering steps outward from 0 in whole fGridStep
  // units, so rows/columns never land on the rim by accident, and a
  // small tolerance makes the boundary test deterministic.
  const G4double tol = 1.0e-6 * CLHEP::mm;
  const G4int nyHalf = (G4int)std::floor((apothem  + tol) / fGridStep);
  const G4int nxHalf = (G4int)std::floor((kHexSide + tol) / fGridStep);

  for (const auto& [hx, hy] : hexCenters) {
    for (G4int iy = -nyHalf; iy <= nyHalf; ++iy) {
      const G4double y = iy * fGridStep;
      for (G4int ix = -nxHalf; ix <= nxHalf; ++ix) {
        const G4double x = ix * fGridStep;
        if (InsideHex(x, y, apothem + tol)) {
          fGridCells.push_back({hx + x, hy + y});
        }
      }
    }
  }

  fGridBuilt = true;

  // Print once on master / serial / first worker
  const G4int threadId = G4Threading::G4GetThreadId();
  if (threadId <= 0) {
    G4cout << "\n=== Grid Scan Configuration ===" << G4endl;
    G4cout << "  Scope:            "
           << (fGridScope == kAllCells ? "ALL cells" : "single cell")
           << G4endl;
    G4cout << "  Hex centers:      " << hexCenters.size() << G4endl;
    G4cout << "  Grid step:        " << fGridStep / CLHEP::mm << " mm" << G4endl;
    G4cout << "  Cell area:        "
           << (fGridStep/CLHEP::mm)*(fGridStep/CLHEP::mm) << " mm^2" << G4endl;
    G4cout << "  Total grid pts:   " << fGridCells.size() << G4endl;
    G4cout << "  Events per pt:    " << fEventsPerCell << G4endl;
    G4cout << "  --> use /run/beamOn "
           << fGridCells.size() * fEventsPerCell << G4endl;
    G4cout << "================================\n" << G4endl;
  }
}

// ---------------------------------------------------------------
//  Generate primaries — dispatch on mode
// ---------------------------------------------------------------
void SipmBarPrimaryGeneratorAction::GeneratePrimaries(G4Event* event)
{
  fStartZ = fDetector->GetUpstreamFaceZ() - 1.0 * CLHEP::mm;

  G4double x = fImpactPoint.x();
  G4double y = fImpactPoint.y();

  switch (fMode) {

    case kFixed: {
      // Use whatever was set via /sipm/gun/impactX, /sipm/gun/impactY
      // (already in fImpactPoint — nothing to do)
      break;
    }

    case kRandom: {
      // Sample uniformly over the beam spot, centred on the central cell.
      const G4double apothem = kHexSide * std::sqrt(3.) / 2.;

      if (fSpotShape == kSpotDisk && fSpotRadius > 0.) {
        // Uniform-area sampling inside a disk of radius fSpotRadius. The
        // sqrt() on the radius is what makes the density uniform in AREA
        // (r = R*sqrt(U)); using r = R*U would pile particles near the
        // centre. Clipped to the hexagon so a spot larger than the cell
        // still never fires outside the scintillator.
        do {
          const G4double r   = fSpotRadius * std::sqrt(G4UniformRand());
          const G4double phi = 2.*CLHEP::pi * G4UniformRand();
          x = r * std::cos(phi);
          y = r * std::sin(phi);
        } while (!InsideHex(x, y, apothem));
      } else {
        // Full hexagonal cell face (~5.85 cm^2). Original default behaviour.
        do {
          x = (2.*G4UniformRand() - 1.) * kHexSide;
          y = (2.*G4UniformRand() - 1.) * kHexSide;
        } while (!InsideHex(x, y, apothem));
      }

      fImpactPoint.setX(x);
      fImpactPoint.setY(y);
      fCurrentGridID = -1;  // not on a grid
      break;
    }

    case kGrid: {
      if (!fGridBuilt) BuildGridCells();
      if (fGridCells.empty()) {
        G4cerr << "ERROR: No grid cells inside hexagon!" << G4endl;
        return;
      }

      // ============================================================
      //  Use the GLOBAL event ID to look up which grid cell to fire.
      //
      //  Mapping: gridCellIdx = (eventID / eventsPerCell) % nCells
      //
      //  Example with 23 cells × 100 events/cell = 2300 events:
      //    eventID    0..99   → cell 0
      //    eventID  100..199  → cell 1
      //    eventID  200..299  → cell 2
      //    ...
      //    eventID 2200..2299 → cell 22
      //
      //  Threading is irrelevant — each event independently looks up
      //  its assigned cell. With /run/beamOn 2300 you get exactly
      //  100 events at each of the 23 positions.
      // ============================================================
      const G4int eventID = event->GetEventID();
      const G4int nCells  = (G4int)fGridCells.size();
      const G4int gridIdx = (eventID / fEventsPerCell) % nCells;

      // Detect transition to a new cell (only print on the first
      // event ID of each cell — thread 0 only, to avoid spam)
      const G4bool firstInCell = (eventID % fEventsPerCell == 0);
      if (firstInCell && G4Threading::G4GetThreadId() <= 0) {
        const auto& c = fGridCells[gridIdx];
        G4cout << ">>> Grid cell " << gridIdx
               << "/" << nCells - 1
               << "  pos=(" << c.first / CLHEP::mm
               << ", " << c.second / CLHEP::mm << ") mm" << G4endl;
      }

      fCurrentGridID = gridIdx;
      const auto& c = fGridCells[gridIdx];
      x = c.first;
      y = c.second;
      fImpactPoint.setX(x);
      fImpactPoint.setY(y);
      break;
    }
  }

  fParticleGun->SetParticlePosition(G4ThreeVector(x, y, fStartZ));
  fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., 1.));
  fParticleGun->GeneratePrimaryVertex(event);
}