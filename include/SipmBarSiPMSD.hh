#pragma once

#include "SipmBarSiPMHit.hh"

#include <G4VSensitiveDetector.hh>

#include <array>

// SiPM sensitive detector: kills every optical photon entering a SiPM and
// records it as detected with probability PDE(lambda) x pdeScale.
class SipmBarSiPMSD : public G4VSensitiveDetector
{
 public:
  // bottomFaceOnly: count only photons entering through the -z face (halfZ =
  // half-thickness of the SiPM box). activeHalfX/Y > 0: count only inside
  // this centred active area. Other photons are absorbed without counting.
  SipmBarSiPMSD(const G4String& name, G4int sipmCount,
                G4bool bottomFaceOnly = false, G4double halfZ = 0.,
                G4double activeHalfX = 0., G4double activeHalfY = 0.,
                G4double pdeScale = 1.);
  ~SipmBarSiPMSD() override = default;

  void Initialize(G4HCofThisEvent* hce) override;
  G4bool ProcessHits(G4Step* step, G4TouchableHistory* history) override;
  void EndOfEvent(G4HCofThisEvent* hce) override;

  // Delays added to the arrival time of every detected photon:
  // cascade = sum of four exponentials with means taus (not for Cherenkov
  // photons), sptrSigma > 0 = Gaussian single-photon time resolution.
  void SetTiming(G4bool cascade, const std::array<G4double, 4>& taus,
                 G4double sptrSigma);

  // PDE at this wavelength (selected SipmPde curve, without pdeScale).
  static G4double PDE(G4double wavelength_nm);

  SipmBarSiPMHitsCollection* GetHitsCollection() const
  {
    return fHitsCollection;
  }

 private:
  G4int fSipmCount;
  SipmBarSiPMHitsCollection* fHitsCollection;
  G4int fHitsCollectionId;
  G4bool   fBottomFaceOnly = false;
  G4double fHalfZ          = 0.;
  G4double fActiveHalfX    = 0.;   // <= 0: whole face active
  G4double fActiveHalfY    = 0.;
  G4double fPdeScale       = 1.;
  G4bool   fCascade        = false;
  std::array<G4double, 4> fCascadeTau{};
  G4double fSptrSigma      = 0.;
};