#include "SipmBarScoringPlaneSD.hh"
#include "SipmBarDetectorConstruction.hh"

#include <G4Step.hh>
#include <G4Track.hh>
#include <G4HCofThisEvent.hh>
#include <G4SDManager.hh>
#include <G4ParticleDefinition.hh>

SipmBarScoringPlaneSD::SipmBarScoringPlaneSD(const G4String& name,
                                              SipmBarDetectorConstruction* detector)
  : G4VSensitiveDetector(name), fDetector(detector)
{
  collectionName.insert("ScoringHits");
}

void SipmBarScoringPlaneSD::Initialize(G4HCofThisEvent* hce)
{
  fHitsCollection =
    new SipmBarScoringPlaneHitsCollection(SensitiveDetectorName, collectionName[0]);

  if (fHCID < 0) {
    fHCID = G4SDManager::GetSDMpointer()->GetCollectionID(fHitsCollection);
  }

  hce->AddHitsCollection(fHCID, fHitsCollection);
}

// Adds a hit for a track on its first step inside the plane.
G4bool SipmBarScoringPlaneSD::ProcessHits(G4Step* step, G4TouchableHistory*)
{
  if (!fDetector->GetScoringEnabled()) return false;

  // Only on entry (pre-step point on the boundary), so each crossing counts once.
  if (step->GetPreStepPoint()->GetStepStatus() != fGeomBoundary) {
    return false;
  }

  auto* track = step->GetTrack();
  const G4double charge    = track->GetDefinition()->GetPDGCharge();
  const G4bool   isCharged = (charge != 0.0);

  if (!isCharged && !fDetector->GetScoringCountNeutrals()) {
    return false;
  }

  const G4ThreeVector pos  = step->GetPreStepPoint()->GetPosition();
  const G4double      eKin = step->GetPreStepPoint()->GetKineticEnergy();

  auto* hit = new SipmBarScoringPlaneHit(track->GetTrackID(),
                                          track->GetDefinition()->GetPDGEncoding(),
                                          charge, pos, eKin);
  fHitsCollection->insert(hit);
  return true;
}