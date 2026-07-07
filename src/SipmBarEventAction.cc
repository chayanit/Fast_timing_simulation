#include "SipmBarEventAction.hh"
#include "SipmBarPrimaryGeneratorAction.hh"
#include "SipmBarSiPMHit.hh"
#include "SipmBarSteppingAction.hh"
#include "SipmBarRunAction.hh"

#include <G4AnalysisManager.hh>
#include <G4Event.hh>
#include <G4HCofThisEvent.hh>
#include <G4SDManager.hh>
#include <G4SystemOfUnits.hh>
#include <G4RunManager.hh>

#include "SipmBarProgress.hh"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

SipmBarEventAction::SipmBarEventAction(
  SipmBarPrimaryGeneratorAction* generator, G4int sipmCount)
  : G4UserEventAction(),
    fGenerator(generator),
    fSipmCount(sipmCount),
    fSipmHCID(-1)
{}

void SipmBarEventAction::BeginOfEventAction(const G4Event*)
{
  if (fSipmHCID == -1) {
    fSipmHCID = G4SDManager::GetSDMpointer()
                    ->GetCollectionID("SiPMSD/SipmHits");
  }
  SipmBarSteppingAction::ResetCounters();
}

void SipmBarEventAction::EndOfEventAction(const G4Event* event)
{
  // Advance the progress bar once per event
  SipmProgress::Tick();

  if (fSipmHCID < 0) return;

  auto* hce = event->GetHCofThisEvent();
  if (!hce) return;

  const auto* hitsCollection =
    static_cast<SipmBarSiPMHitsCollection*>(hce->GetHC(fSipmHCID));
  if (!hitsCollection) return;

  const G4double kNaN = std::numeric_limits<G4double>::quiet_NaN();
  std::vector<G4int>    photonCounts(fSipmCount, 0);
  std::vector<G4double> charges(fSipmCount, 0.);
  std::vector<G4double> firstTimes(fSipmCount, kNaN);
  std::vector<G4int>    directPhotons(fSipmCount, 0);
  std::vector<G4int>    reflectedPhotons(fSipmCount, 0);
  std::vector<G4double> meanWavelengths(fSipmCount, kNaN);
  std::vector<G4double> meanPDEs(fSipmCount, kNaN);
  std::vector<G4double> meanReflections(fSipmCount, kNaN);
  std::vector<G4int>    maxReflections(fSipmCount, 0);
  std::vector<G4double> firstDirectTimes(fSipmCount, kNaN);
  std::vector<G4double> firstReflectedTimes(fSipmCount, kNaN);
  std::vector<G4double> meanScatters(fSipmCount, kNaN);
  std::vector<G4int>    maxScatters(fSipmCount, 0);
  std::vector<G4int>    directScattered(fSipmCount, 0);
  std::vector<G4int>    reflectedScattered(fSipmCount, 0);
  G4int    totalPhotons    = 0;
  G4int    totalDirect     = 0;
  G4int    totalReflected  = 0;
  G4int    totalReflSum    = 0;
  G4double totalCharge     = 0.;

  // Optical photons CREATED this event (= in this grid region), counted by
  // the stepping action.
  const G4int producedPhotons = SipmBarSteppingAction::GetProducedCount();

  auto* runAction = const_cast<SipmBarRunAction*>(
      static_cast<const SipmBarRunAction*>(
          G4RunManager::GetRunManager()->GetUserRunAction()));
  auto& allTimes = runAction->AllPhotonTimeBuffers();   // [sipm][times]
  auto& anyG = runAction->FirstNGlobalBuffers();
  auto& anyL = runAction->FirstNLocalBuffers();
  auto& anyP = runAction->FirstNPathBuffers();
  auto& dirG = runAction->FirstNDirectGlobalBuffers();
  auto& dirL = runAction->FirstNDirectLocalBuffers();
  auto& dirP = runAction->FirstNDirectPathBuffers();
  auto& refG = runAction->FirstNReflectedGlobalBuffers();
  auto& refL = runAction->FirstNReflectedLocalBuffers();
  auto& refP = runAction->FirstNReflectedPathBuffers();
  const G4int kNvals[3] = {5, 10, 15};

  for (auto& vec : allTimes) vec.clear();
  for (auto* buf : {&anyG, &anyL, &anyP, &dirG, &dirL, &dirP, &refG, &refL, &refP})
    for (auto& grp : *buf)
      for (auto& vec : grp)
        vec.clear();

  // Copy a list of G4 quantities into a buffer vector, dividing by `unit`.
  const auto push_div = [](std::vector<double>& dst,
                           const std::vector<G4double>& src, G4double unit) {
    dst.reserve(src.size());
    for (const auto v : src) dst.push_back(v / unit);
  };

  for (size_t i = 0; i < hitsCollection->GetSize(); ++i) {
    auto* hit = (*hitsCollection)[i];
    if (!hit) continue;
    const auto id = hit->GetId();
    if (id < 0 || id >= fSipmCount) continue;

    const G4int n        = hit->GetPhotonCount();
    photonCounts[id]     = n;
    charges[id]          = hit->GetAccumulatedCharge();
    directPhotons[id]    = hit->GetDirectPhotonCount();
    reflectedPhotons[id] = hit->GetReflectedPhotonCount();
    maxReflections[id]   = hit->GetMaxReflections();
    maxScatters[id]        = hit->GetMaxScatters();
    directScattered[id]    = hit->GetDirectScatteredCount();
    reflectedScattered[id] = hit->GetReflectedScatteredCount();

    if (n > 0) {
      firstTimes[id]      = hit->GetFirstHitTime() / CLHEP::ns;
      meanWavelengths[id] = hit->GetMeanWavelength() / static_cast<G4double>(n);
      meanPDEs[id]        = hit->GetMeanPDE()        / static_cast<G4double>(n);
      meanReflections[id] = hit->GetMeanReflections();
      meanScatters[id]    = hit->GetMeanScatters();

      if (hit->GetDirectPhotonCount() > 0)
        firstDirectTimes[id] = hit->GetFirstDirectTime() / CLHEP::ns;
      if (hit->GetReflectedPhotonCount() > 0)
        firstReflectedTimes[id] = hit->GetFirstReflectedTime() / CLHEP::ns;

      push_div(allTimes[id], hit->GetSortedAllTimes(), CLHEP::ns);

      for (G4int nIdx = 0; nIdx < 3; ++nIdx) {
        const G4int N = kNvals[nIdx];
        push_div(anyG[nIdx][id], hit->GetFirstNGlobal(N),          CLHEP::ns);
        push_div(anyL[nIdx][id], hit->GetFirstNLocal(N),           CLHEP::ns);
        push_div(anyP[nIdx][id], hit->GetFirstNPath(N),            CLHEP::mm);
        push_div(dirG[nIdx][id], hit->GetFirstNDirectGlobal(N),    CLHEP::ns);
        push_div(dirL[nIdx][id], hit->GetFirstNDirectLocal(N),     CLHEP::ns);
        push_div(dirP[nIdx][id], hit->GetFirstNDirectPath(N),      CLHEP::mm);
        push_div(refG[nIdx][id], hit->GetFirstNReflectedGlobal(N), CLHEP::ns);
        push_div(refL[nIdx][id], hit->GetFirstNReflectedLocal(N),  CLHEP::ns);
        push_div(refP[nIdx][id], hit->GetFirstNReflectedPath(N),   CLHEP::mm);
      }
    }

    totalPhotons   += n;
    totalDirect    += hit->GetDirectPhotonCount();
    totalReflected += hit->GetReflectedPhotonCount();
    totalReflSum   += hit->GetSumReflections();
    totalCharge    += charges[id];
  }

  auto* analysis = G4AnalysisManager::Instance();
  const auto impact = fGenerator->GetImpactPoint();
  const auto startZ = fGenerator->GetStartZ();

  analysis->FillNtupleDColumn(0, impact.x() / CLHEP::mm);
  analysis->FillNtupleDColumn(1, impact.y() / CLHEP::mm);
  analysis->FillNtupleDColumn(2, startZ     / CLHEP::mm);
  analysis->FillNtupleIColumn(3, totalPhotons);
  analysis->FillNtupleDColumn(4, totalCharge / (1e-12 * CLHEP::coulomb));
  analysis->FillNtupleIColumn(5, totalDirect);
  analysis->FillNtupleIColumn(6, totalReflected);
  const G4double meanRefl = totalPhotons > 0
        ? static_cast<G4double>(totalReflSum) / totalPhotons : 0.;
  analysis->FillNtupleDColumn(7, meanRefl);
  analysis->FillNtupleIColumn(8, producedPhotons);

  G4int col = 9;
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleIColumn(col++, photonCounts[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleDColumn(col++, charges[i] / (1e-12 * CLHEP::coulomb));
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleDColumn(col++, firstTimes[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleIColumn(col++, directPhotons[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleIColumn(col++, reflectedPhotons[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleDColumn(col++, meanWavelengths[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleDColumn(col++, meanPDEs[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleDColumn(col++, meanReflections[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleIColumn(col++, maxReflections[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleDColumn(col++, firstDirectTimes[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleDColumn(col++, firstReflectedTimes[i]);

  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleDColumn(col++, meanScatters[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleIColumn(col++, maxScatters[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleIColumn(col++, directScattered[i]);
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleIColumn(col++, reflectedScattered[i]);

  analysis->AddNtupleRow();
}