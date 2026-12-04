#pragma once

#include "SipmBarPhotonMapHit.hh"

#include <G4VSensitiveDetector.hh>

#include <unordered_set>

class SipmBarDetectorConstruction;
class G4Step;
class G4HCofThisEvent;

// Photon arrival map: sensitive detector on the thin "skin" at the +z face
// of each tile (/sipm/map/enable). It counts photons reaching the top face
// without killing them, so the light transport is unchanged. Each photon
// counts once unless /sipm/map/countRepeats is true.
class SipmBarPhotonMapSD : public G4VSensitiveDetector
{
public:
  SipmBarPhotonMapSD(const G4String& name,
                     const SipmBarDetectorConstruction* detector);
  ~SipmBarPhotonMapSD() override = default;

  void   Initialize(G4HCofThisEvent* hce) override;
  G4bool ProcessHits(G4Step* step, G4TouchableHistory* history) override;

private:
  const SipmBarDetectorConstruction* fDetector;
  SipmBarPhotonMapHitsCollection* fHitsCollection = nullptr;
  G4int fHCID = -1;

  // Track IDs already counted this event (countRepeats off).
  std::unordered_set<G4int> fSeen;

  // Arrivals this event, for the position prescale (keep every Nth).
  long fArrivalCounter = 0;
};
