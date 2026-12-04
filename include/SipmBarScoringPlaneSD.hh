#pragma once

#include "SipmBarScoringPlaneHit.hh"

#include <G4VSensitiveDetector.hh>

class SipmBarDetectorConstruction;
class G4Step;
class G4HCofThisEvent;

// Scoring plane behind the tungsten: records every track entering it
// (charged always, neutral only with /sipm/scoring/countNeutrals).
class SipmBarScoringPlaneSD : public G4VSensitiveDetector
{
public:
  SipmBarScoringPlaneSD(const G4String& name, SipmBarDetectorConstruction* detector);
  ~SipmBarScoringPlaneSD() override = default;

  void   Initialize(G4HCofThisEvent* hce) override;
  G4bool ProcessHits(G4Step* step, G4TouchableHistory* history) override;

private:
  SipmBarDetectorConstruction* fDetector;
  SipmBarScoringPlaneHitsCollection* fHitsCollection = nullptr;
  G4int fHCID = -1;
};