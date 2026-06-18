#pragma once

#include "SipmBarSiPMHit.hh"

#include <G4VSensitiveDetector.hh>

class SipmBarSiPMSD : public G4VSensitiveDetector
{
 public:
  SipmBarSiPMSD(const G4String& name, G4int sipmCount);
  ~SipmBarSiPMSD() override = default;

  void Initialize(G4HCofThisEvent* hce) override;
  G4bool ProcessHits(G4Step* step, G4TouchableHistory* history) override;
  void EndOfEvent(G4HCofThisEvent* hce) override;

  SipmBarSiPMHitsCollection* GetHitsCollection() const
  {
    return fHitsCollection;
  }

 private:
  G4int fSipmCount;
  SipmBarSiPMHitsCollection* fHitsCollection;
  G4int fHitsCollectionId;
  G4double fGain;
};
