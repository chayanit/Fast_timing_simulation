#include "SipmBarSiPMSD.hh"
#include "SipmBarSteppingAction.hh"
#include "SipmPde.hh"

#include <G4HCofThisEvent.hh>
#include <G4OpticalPhoton.hh>
#include <G4SDManager.hh>
#include <G4Step.hh>
#include <G4Track.hh>
#include <G4VTouchable.hh>
#include <G4NavigationHistory.hh>
#include <G4ThreeVector.hh>
#include <G4SystemOfUnits.hh>
#include <G4VProcess.hh>
#include <G4OpticalParameters.hh>
#include <G4Exception.hh>

#include <Randomize.hh>
#include <G4AnalysisManager.hh>

#include <algorithm>
#include <cmath>

G4double SipmBarSiPMSD::PDE(G4double wavelength_nm)
{
  return SipmPde::Value(wavelength_nm);
}

SipmBarSiPMSD::SipmBarSiPMSD(const G4String& name, G4int sipmCount,
                             G4bool bottomFaceOnly, G4double halfZ,
                             G4double activeHalfX, G4double activeHalfY,
                             G4double pdeScale)
  : G4VSensitiveDetector(name),
    fSipmCount(sipmCount),
    fHitsCollection(nullptr),
    fHitsCollectionId(-1),
    fBottomFaceOnly(bottomFaceOnly),
    fHalfZ(halfZ),
    fActiveHalfX(activeHalfX),
    fActiveHalfY(activeHalfY),
    fPdeScale(pdeScale)
{
  collectionName.insert("SipmHits");
}

void SipmBarSiPMSD::SetTiming(G4bool cascade,
                              const std::array<G4double, 4>& taus,
                              G4double sptrSigma)
{
  fCascade    = cascade;
  fCascadeTau = taus;
  fSptrSigma  = sptrSigma;
  // Photons re-emitted by OpWLS after a Cherenkov parent would get the full
  // scintillation cascade (Note 1, remark 2: they need a 3-step one).
  if (fCascade &&
      G4OpticalParameters::Instance()->GetProcessActivation("Cerenkov")) {
    G4Exception("SipmBarSiPMSD::SetTiming", "Cascade01", JustWarning,
                "emissionModel cascade4 with Cherenkov on: Cherenkov photons "
                "get no emission delay, but their OpWLS re-emissions get the "
                "full scintillation cascade. Turn Cherenkov off for now.");
  }
}

// One hit per SiPM, created at the start of every event.
void SipmBarSiPMSD::Initialize(G4HCofThisEvent* hce)
{
  fHitsCollection =
    new SipmBarSiPMHitsCollection(SensitiveDetectorName, collectionName[0]);

  if (fHitsCollectionId < 0) {
    fHitsCollectionId =
      G4SDManager::GetSDMpointer()->GetCollectionID(fHitsCollection);
  }

  hce->AddHitsCollection(fHitsCollectionId, fHitsCollection);

  for (G4int i = 0; i < fSipmCount; ++i) {
    auto* hit = new SipmBarSiPMHit(i);
    fHitsCollection->insert(hit);
  }
}

// Optical photon entering a SiPM: kill it, apply face/area cuts and the
// PDE, and add it to the hit of that SiPM.
G4bool SipmBarSiPMSD::ProcessHits(G4Step* step, G4TouchableHistory*)
{
  auto* track = step->GetTrack();
  if (track->GetDefinition() != G4OpticalPhoton::Definition())
    return false;

  const G4double energy_eV = track->GetKineticEnergy() / CLHEP::eV;
  const G4double wl_nm     = (energy_eV > 0) ? 1239.84 / energy_eV : 0.;
  const G4double pde       = std::min(1., fPdeScale * PDE(wl_nm));

  track->SetTrackStatus(fStopAndKill);

  // Entry point in the SiPM frame: bottom face is z = -fHalfZ.
  if (fBottomFaceOnly) {
    const auto* pre = step->GetPreStepPoint();
    const auto& touch = pre->GetTouchableHandle();
    const G4ThreeVector local =
        touch->GetHistory()->GetTopTransform().TransformPoint(pre->GetPosition());
    if (local.z() > -fHalfZ + 1.e-4 * CLHEP::mm) return false;

    // Outside the active area: dead border.
    if (fActiveHalfX > 0. && std::abs(local.x()) > fActiveHalfX) return false;
    if (fActiveHalfY > 0. && std::abs(local.y()) > fActiveHalfY) return false;
  }

  static G4ThreadLocal G4int hAtSiPM = -1, hDetected = -1;
  auto* analysis = G4AnalysisManager::Instance();
  if (hAtSiPM < 0) {
    hAtSiPM   = analysis->GetH1Id("lambdaAtSiPM");
    hDetected = analysis->GetH1Id("lambdaDetected");
  }
  analysis->FillH1(hAtSiPM, wl_nm);

  if (G4UniformRand() >= pde) return false;

  const G4int nReflections = SipmBarSteppingAction::GetReflectionCount(
                                  track->GetTrackID());
  const G4int nScatters    = SipmBarSteppingAction::GetScatterCount(
                                  track->GetTrackID());

  // globalT: arrival time (t = 0 at the gun); localT: time since the
  // photon was produced; pathLen: its track length.
  G4double globalT = step->GetPreStepPoint()->GetGlobalTime();
  // Emission cascade: Geant4 emitted this photon with no delay
  // (emissionModel cascade4), so add it here. Cherenkov light is prompt.
  if (fCascade) {
    const auto* creator = track->GetCreatorProcess();
    if (!creator || creator->GetProcessName() != "Cerenkov") {
      for (const G4double tau : fCascadeTau)
        if (tau > 0.) globalT += G4RandExponential::shoot(tau);
    }
  }
  if (fSptrSigma > 0.) globalT += G4RandGauss::shoot(0., fSptrSigma);
  const G4double localT   = track->GetLocalTime();
  const G4double pathLen  = track->GetTrackLength();
  const auto     copyNo   = step->GetPreStepPoint()
                                ->GetTouchableHandle()->GetCopyNumber();

  if (copyNo < 0 || copyNo >= fSipmCount) return false;

  auto* hit = (*fHitsCollection)[copyNo];
  if (!hit) return false;

  hit->AddPhoton(globalT, localT, pathLen,
                 nReflections, nScatters, wl_nm, pde);
  analysis->FillH1(hDetected, wl_nm);
  return true;
}

void SipmBarSiPMSD::EndOfEvent(G4HCofThisEvent*)
{
}