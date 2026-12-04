#include "SipmBarPhotonMapSD.hh"
#include "SipmBarDetectorConstruction.hh"
#include "SipmBarSteppingAction.hh"
#include "SipmBarSiPMSD.hh"

#include <G4HCofThisEvent.hh>
#include <G4OpticalPhoton.hh>
#include <G4SDManager.hh>
#include <G4Step.hh>
#include <G4Track.hh>
#include <G4TouchableHistory.hh>
#include <G4SystemOfUnits.hh>

#include <Randomize.hh>

SipmBarPhotonMapSD::SipmBarPhotonMapSD(
    const G4String& name, const SipmBarDetectorConstruction* detector)
  : G4VSensitiveDetector(name), fDetector(detector)
{
  collectionName.insert("PhotonMapHits");
}

// One empty map hit per tile at the start of each event.
void SipmBarPhotonMapSD::Initialize(G4HCofThisEvent* hce)
{
  fHitsCollection = new SipmBarPhotonMapHitsCollection(SensitiveDetectorName,
                                                        collectionName[0]);

  if (fHCID < 0) {
    fHCID = G4SDManager::GetSDMpointer()->GetCollectionID(fHitsCollection);
  }
  hce->AddHitsCollection(fHCID, fHitsCollection);

  const G4int nTiles = fDetector->GetMapTileCount();
  const G4int nBins  = fDetector->GetMapNBins();
  for (G4int t = 0; t < nTiles; ++t) {
    fHitsCollection->insert(new SipmBarPhotonMapHit(t, nBins));
  }

  fSeen.clear();
  fArrivalCounter = 0;
}

// Optical photon leaving the skin through the top face: add it to the map.
G4bool SipmBarPhotonMapSD::ProcessHits(G4Step* step, G4TouchableHistory*)
{
  auto* track = step->GetTrack();
  if (track->GetDefinition() != G4OpticalPhoton::Definition()) return false;

  auto* post = step->GetPostStepPoint();
  if (post->GetStepStatus() != fGeomBoundary) return false;

  // Outward-going only.
  if (track->GetMomentumDirection().z() <= 0.) return false;

  const auto touchable = step->GetPreStepPoint()->GetTouchableHandle();
  if (!touchable) return false;

  // Position in the tile frame (the frame the map is binned in).
  const G4ThreeVector local =
      touchable->GetHistory()->GetTopTransform().TransformPoint(
          post->GetPosition());

  const G4double halfZ = 0.5 * fDetector->GetMapSkinThickness();
  const G4double tol   = 1.e-6 * CLHEP::mm;

  // Top face only, not the side faces.
  if (local.z() < halfZ - tol) return false;

  const G4int tile = touchable->GetCopyNumber();
  if (tile < 0 || tile >= fDetector->GetMapTileCount()) return false;

  // Optional PDE weighting (/sipm/map/applyPDE).
  if (fDetector->GetMapApplyPDE()) {
    const G4double eV_ = track->GetKineticEnergy() / CLHEP::eV;
    const G4double wl  = (eV_ > 0.) ? 1239.84 / eV_ : 0.;
    if (G4UniformRand() >= fDetector->GetPdeScale() * SipmBarSiPMSD::PDE(wl))
      return false;
  }

  if (!fDetector->GetMapCountRepeats()) {
    const G4int id = track->GetTrackID();
    if (!fSeen.insert(id).second) return false;   // already counted
  }

  const G4int bin = fDetector->MapBinIndex(local.x(), local.y());
  if (bin < 0) return false;

  // dt from the primary's entry into this tile; global time if no primary
  // entered it (then never in the window).
  const G4double t0 = SipmBarSteppingAction::GetTileEntryTime(tile);
  const G4double dt = (t0 < SipmBarSteppingAction::kNoEntryTime)
                    ? post->GetGlobalTime() - t0
                    : post->GetGlobalTime();

  const G4bool inWindow = (t0 < SipmBarSteppingAction::kNoEntryTime) &&
                          (dt >= 0.) &&
                          (dt <= fDetector->GetMapTimeWindow());

  const G4bool direct =
      (SipmBarSteppingAction::GetReflectionCount(track->GetTrackID()) == 0);

  auto* hit = (*fHitsCollection)[tile];
  if (!hit) return false;
  hit->Add(bin, dt, inWindow, direct);

  // Un-binned record of every Nth arrival with its muon's impact point.
  if (fDetector->GetMapRecordPositions()) {
    const long n = ++fArrivalCounter;
    if (n % fDetector->GetMapPositionPrescale() == 0) {
      G4double ox = 0., oy = 0.;
      SipmBarSteppingAction::GetTrackOrigin(track->GetParentID(), ox, oy);
      hit->AddRecord(local.x(), local.y(), dt, ox, oy, direct);
    }
  }

  // The photon is not killed: it can still reflect back into the tile.
  return true;
}