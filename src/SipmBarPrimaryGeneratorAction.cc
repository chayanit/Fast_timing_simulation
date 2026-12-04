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
  // Start 1 mm in front of the most upstream face (tungsten or first plane).
  fStartZ = detector->GetUpstreamFaceZ() - 1.0 * CLHEP::mm;
  fParticleGun->SetParticlePosition(G4ThreeVector(0., 0., fStartZ));
}

SipmBarPrimaryGeneratorAction::~SipmBarPrimaryGeneratorAction()
{
  delete fParticleGun;
  delete fMessenger;
}

// Sets the fixed-mode impact point, clipped to the honeycomb.
void SipmBarPrimaryGeneratorAction::SetImpactPoint(G4double x, G4double y)
{
  const G4double maxX = fDetector->GetScintHalfLengthX() - 0.5 * CLHEP::mm;
  const G4double maxY = fDetector->GetScintHalfLengthY() - 0.5 * CLHEP::mm;
  fImpactPoint.setX(std::clamp(x, -maxX, maxX));
  fImpactPoint.setY(std::clamp(y, -maxY, maxY));
}

// True if (x, y) lies inside a hexagon of this apothem centred at 0.
bool SipmBarPrimaryGeneratorAction::InsideHex(G4double x, G4double y,
                                               G4double apothem) const
{
  return std::abs(y) <= apothem &&
         std::abs(x) * std::sqrt(3.) / 2. + std::abs(y) / 2. <= apothem;
}

// ---------------------------------------------------------------
//  Builds the list of grid points inside the central hexagon (scope
//  single) or every hexagon (scope all). Every thread builds the same
//  list; the event ID selects the point to fire at.
// ---------------------------------------------------------------
void SipmBarPrimaryGeneratorAction::BuildGridCells()
{
  fGridCells.clear();
  const G4double hexSide = fDetector->GetHexSide();
  const G4double apothem = fDetector->GetHexApothem();

  // List of hex-center offsets to scan
  std::vector<std::pair<G4double, G4double>> hexCenters;
  if (fGridScope == kSingleCell) {
    hexCenters.push_back({0., 0.});
  } else {
    const auto& offsets = fDetector->GetCellOffsets();
    for (const auto& off : offsets) {
      hexCenters.push_back({off.x(), off.y()});
    }
  }

  // Grid centred on each cell (symmetric about x = 0 and y = 0); the
  // tolerance makes points on the rim count deterministically.
  const G4double tol = 1.0e-6 * CLHEP::mm;
  const G4int nyHalf = (G4int)std::floor((apothem  + tol) / fGridStep);
  const G4int nxHalf = (G4int)std::floor((hexSide  + tol) / fGridStep);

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
    G4cout << "  Vertices/event:   "
           << (fVerticesPerEvent <= 0 ? (G4int)fGridCells.size()
                                      : fVerticesPerEvent) << G4endl;
    {
      const G4int nPer = (fVerticesPerEvent <= 0)
                       ? (G4int)fGridCells.size()
                       : std::min<G4int>(fVerticesPerEvent,
                                         (G4int)fGridCells.size());
      const G4int nBlocks = (nPer > 0)
                          ? ((G4int)fGridCells.size() + nPer - 1) / nPer : 1;
      G4cout << "  --> use /run/beamOn " << nBlocks * fEventsPerCell
             << G4endl;
    }
    G4cout << "================================\n" << G4endl;
  }
}

// ---------------------------------------------------------------
//  Fires the primaries of one event: fixed point, random over the beam
//  spot, or grid points.
// ---------------------------------------------------------------
void SipmBarPrimaryGeneratorAction::GeneratePrimaries(G4Event* event)
{
  fStartZ = fDetector->GetUpstreamFaceZ() - 1.0 * CLHEP::mm;

  fVertexPoints.clear();

  G4double x = fImpactPoint.x();
  G4double y = fImpactPoint.y();

  switch (fMode) {

    case kFixed: {
      // /sipm/gun/impactX, impactY
      fVertexPoints.push_back({x, y});
      break;
    }

    case kRandom: {
      // Uniform over the beam spot of the central cell; verticesPerEvent
      // independent samples per event.
      const G4double hexSide = fDetector->GetHexSide();
      const G4double apothem = fDetector->GetHexApothem();
      const G4int nSamples = std::max(1, fVerticesPerEvent);

      for (G4int k = 0; k < nSamples; ++k) {
        if (fSpotShape == kSpotDisk && fSpotRadius > 0.) {
          // Uniform in the disk area (r = R*sqrt(U)), clipped to the hexagon.
          do {
            const G4double r   = fSpotRadius * std::sqrt(G4UniformRand());
            const G4double phi = 2.*CLHEP::pi * G4UniformRand();
            x = r * std::cos(phi);
            y = r * std::sin(phi);
          } while (!InsideHex(x, y, apothem));
        } else {
          // Whole hexagon face.
          do {
            x = (2.*G4UniformRand() - 1.) * hexSide;
            y = (2.*G4UniformRand() - 1.) * hexSide;
          } while (!InsideHex(x, y, apothem));
        }
        fVertexPoints.push_back({x, y});
      }

      fImpactPoint.setX(fVertexPoints.front().first);
      fImpactPoint.setY(fVertexPoints.front().second);
      fCurrentGridID = -1;  // not on a grid
      break;
    }

    case kGrid: {
      if (!fGridBuilt) BuildGridCells();
      if (fGridCells.empty()) {
        G4cerr << "ERROR: No grid cells inside hexagon!" << G4endl;
        return;
      }

      const G4int eventID = event->GetEventID();
      const G4int nCells  = (G4int)fGridCells.size();

      // Points in this event: all (<= 0) or a consecutive block of N.
      const G4int nPerEvent =
        (fVerticesPerEvent <= 0) ? nCells
                                 : std::min(fVerticesPerEvent, nCells);

      G4int startIdx = 0;
      if (nPerEvent >= nCells) {
        startIdx = 0;
      } else if (nPerEvent == 1) {
        // One point per event: eventsPerCell events per point in turn.
        startIdx = (eventID / fEventsPerCell) % nCells;
      } else {
        // N points per event: the block moves on by N every
        // eventsPerCell events.
        const G4int block = (eventID / fEventsPerCell);
        startIdx = (block * nPerEvent) % nCells;
      }

      for (G4int k = 0; k < nPerEvent; ++k) {
        const auto& c = fGridCells[(startIdx + k) % nCells];
        fVertexPoints.push_back({c.first, c.second});
      }

      // Print only on the first event ID of each block, thread 0 only.
      const G4bool firstInBlock = (eventID % fEventsPerCell == 0);
      if (firstInBlock && G4Threading::G4GetThreadId() <= 0) {
        if (nPerEvent == 1) {
          const auto& c = fGridCells[startIdx];
          G4cout << ">>> Grid cell " << startIdx
                 << "/" << nCells - 1
                 << "  pos=(" << c.first / CLHEP::mm
                 << ", " << c.second / CLHEP::mm << ") mm" << G4endl;
        } else {
          G4cout << ">>> Grid block " << startIdx
                 << ".." << (startIdx + nPerEvent - 1) % nCells
                 << "  (" << nPerEvent << " simultaneous vertices of "
                 << nCells << ")" << G4endl;
        }
      }

      fCurrentGridID = startIdx;
      fImpactPoint.setX(fVertexPoints.front().first);
      fImpactPoint.setY(fVertexPoints.front().second);
      break;
    }
  }

  // Warn once if many simultaneous vertices make the event very large
  // (~20 000 optical photons per muon).
  if (!fWarnedVertexCount && fVertexPoints.size() > 50 &&
      G4Threading::G4GetThreadId() <= 0) {
    fWarnedVertexCount = true;
    G4cerr << "\nWARNING: " << fVertexPoints.size()
           << " simultaneous vertices per event (~"
           << fVertexPoints.size() * 20000
           << " optical photons/event).\n"
           << "         Lower /sipm/gun/verticesPerEvent or coarsen "
              "/sipm/gun/gridStep if this run does not finish.\n" << G4endl;
  }

  fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., 1.));
  for (const auto& [vx, vy] : fVertexPoints) {
    fParticleGun->SetParticlePosition(G4ThreeVector(vx, vy, fStartZ));
    fParticleGun->GeneratePrimaryVertex(event);
  }
}