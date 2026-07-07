#include "SipmBarSiPMSD.hh"
#include "SipmBarSteppingAction.hh"

#include <G4HCofThisEvent.hh>
#include <G4OpticalPhoton.hh>
#include <G4SDManager.hh>
#include <G4Step.hh>
#include <G4Track.hh>

#include <Randomize.hh>

namespace {

struct PdePoint { G4double wl_nm; G4double pde; };

G4double InterpPde(G4double wl_nm) {
  static const PdePoint kTable[] = {
    {300, 0.00}, {350, 0.05}, {380, 0.15}, {400, 0.30},
    {420, 0.40}, {450, 0.38}, {500, 0.25}, {550, 0.12},
    {600, 0.05}, {650, 0.02}, {700, 0.00}
  };
  const auto n = sizeof(kTable)/sizeof(kTable[0]);
  if (wl_nm <= kTable[0].wl_nm)   return kTable[0].pde;
  if (wl_nm >= kTable[n-1].wl_nm) return kTable[n-1].pde;
  for (size_t i = 0; i+1 < n; ++i) {
    if (wl_nm >= kTable[i].wl_nm && wl_nm <= kTable[i+1].wl_nm) {
      G4double t = (wl_nm - kTable[i].wl_nm) / (kTable[i+1].wl_nm - kTable[i].wl_nm);
      return kTable[i].pde + t*(kTable[i+1].pde - kTable[i].pde);
    }
  }
  return 0.0;
}

}

SipmBarSiPMSD::SipmBarSiPMSD(const G4String& name, G4int sipmCount)
  : G4VSensitiveDetector(name),
    fSipmCount(sipmCount),
    fHitsCollection(nullptr),
    fHitsCollectionId(-1),
    fGain(1.e6)
{
  collectionName.insert("SipmHits");
}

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

G4bool SipmBarSiPMSD::ProcessHits(G4Step* step, G4TouchableHistory*)
{
  auto* track = step->GetTrack();
  if (track->GetDefinition() != G4OpticalPhoton::Definition())
    return false;

  const G4double energy_eV = track->GetKineticEnergy() / CLHEP::eV;
  const G4double wl_nm     = (energy_eV > 0) ? 1239.84 / energy_eV : 0.;
  const G4double pde       = InterpPde(wl_nm);

  track->SetTrackStatus(fStopAndKill);
  if (G4UniformRand() >= pde) return false;

  const G4int nReflections = SipmBarSteppingAction::GetReflectionCount(
                                  track->GetTrackID());
  const G4int nScatters    = SipmBarSteppingAction::GetScatterCount(
                                  track->GetTrackID());

  //   Three per-photon quantities:
  //   globalT = arrival time on the shared event clock (t=0 at muon shot)
  //   localT  = time since this photon was produced (time-of-flight)
  //   pathLen = total track length travelled (production -> SiPM)
  const G4double globalT  = step->GetPreStepPoint()->GetGlobalTime();
  const G4double localT   = track->GetLocalTime();
  const G4double pathLen  = track->GetTrackLength();
  const auto     copyNo   = step->GetPreStepPoint()
                                ->GetTouchableHandle()->GetCopyNumber();

  if (copyNo < 0 || copyNo >= fSipmCount) return false;

  auto* hit = (*fHitsCollection)[copyNo];
  if (!hit) return false;

  hit->AddPhoton(globalT, localT, pathLen, fGain,
                 nReflections, nScatters, wl_nm, pde);
  return true;
}

void SipmBarSiPMSD::EndOfEvent(G4HCofThisEvent*)
{
}