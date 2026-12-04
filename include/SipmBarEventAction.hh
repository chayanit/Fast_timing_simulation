#pragma once

#include <G4UserEventAction.hh>
#include <globals.hh>

class G4Event;
class SipmBarPrimaryGeneratorAction;

// Collects the SiPM, scoring-plane and photon-map hits of each event and
// writes one ntuple row.
class SipmBarEventAction : public G4UserEventAction
{
 public:
  SipmBarEventAction(SipmBarPrimaryGeneratorAction* generator, G4int sipmCount);
  ~SipmBarEventAction() override = default;

  void BeginOfEventAction(const G4Event* event) override;
  void EndOfEventAction(const G4Event* event) override;

 private:
  SipmBarPrimaryGeneratorAction* fGenerator;
  G4int fSipmCount;
  G4int fSipmHCID;
  G4int fScoringHCID = -1;
  G4int fMapHCID     = -1;
};