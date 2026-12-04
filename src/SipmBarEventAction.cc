#include "SipmBarEventAction.hh"
#include "SipmBarPrimaryGeneratorAction.hh"
#include "SipmBarSiPMHit.hh"
#include "SipmBarSteppingAction.hh"
#include "SipmBarRunAction.hh"
#include "SipmBarScoringPlaneHit.hh"
#include "SipmBarPhotonMapHit.hh"
#include "SipmBarDetectorConstruction.hh"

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

// Looks up the hit collections (once) and resets the per-event counters.
void SipmBarEventAction::BeginOfEventAction(const G4Event*)
{
  auto* sdMgrInit = G4SDManager::GetSDMpointer();

  if (fSipmHCID == -1) {
    // Each SD exists only if its part is enabled: probe without warnings.
    if (sdMgrInit->FindSensitiveDetector("SiPMSD", false)) {
      fSipmHCID = sdMgrInit->GetCollectionID("SiPMSD/SipmHits");
    }
  }
  if (fMapHCID == -1) {
    if (sdMgrInit->FindSensitiveDetector("PhotonMapSD", false)) {
      fMapHCID = sdMgrInit->GetCollectionID("PhotonMapSD/PhotonMapHits");
    }
  }
  if (fScoringHCID == -1) {
    auto* sdMgr = G4SDManager::GetSDMpointer();
    if (sdMgr->FindSensitiveDetector("ScoringPlaneSD", false)) {
      fScoringHCID = sdMgr->GetCollectionID("ScoringPlaneSD/ScoringHits");
    }
  }
  SipmBarSteppingAction::ResetCounters();
}

// Fills the ntuple row and the map histograms for this event.
void SipmBarEventAction::EndOfEventAction(const G4Event* event)
{
  SipmProgress::Tick();

  auto* hce = event->GetHCofThisEvent();
  if (!hce) return;

  // No SiPM collection when the SiPMs are disabled; the row is still written.
  const SipmBarSiPMHitsCollection* hitsCollection =
    (fSipmHCID >= 0)
      ? static_cast<SipmBarSiPMHitsCollection*>(hce->GetHC(fSipmHCID))
      : nullptr;

  const G4double kNaN = std::numeric_limits<G4double>::quiet_NaN();
  std::vector<G4int>    photonCounts(fSipmCount, 0);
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

  // Optical photons created this event (counted by the stepping action).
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

  for (size_t i = 0; hitsCollection && i < hitsCollection->GetSize(); ++i) {
    auto* hit = (*hitsCollection)[i];
    if (!hit) continue;
    const auto id = hit->GetId();
    if (id < 0 || id >= fSipmCount) continue;

    const G4int n        = hit->GetPhotonCount();
    photonCounts[id]     = n;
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
  }

  auto* analysis = G4AnalysisManager::Instance();
  const auto impact = fGenerator->GetImpactPoint();
  const auto startZ = fGenerator->GetStartZ();

  analysis->FillNtupleDColumn(0, impact.x() / CLHEP::mm);
  analysis->FillNtupleDColumn(1, impact.y() / CLHEP::mm);
  analysis->FillNtupleDColumn(2, startZ     / CLHEP::mm);
  analysis->FillNtupleIColumn(3, totalPhotons);
  analysis->FillNtupleIColumn(4, totalDirect);
  analysis->FillNtupleIColumn(5, totalReflected);
  const G4double meanRefl = totalPhotons > 0
        ? static_cast<G4double>(totalReflSum) / totalPhotons : 0.;
  analysis->FillNtupleDColumn(6, meanRefl);
  analysis->FillNtupleIColumn(7, producedPhotons);
  analysis->FillNtupleIColumn(runAction->GetMapNPrimariesColID(),
                               fGenerator->GetVertexCount());

  G4int col = 8;
  for (G4int i = 0; i < fSipmCount; ++i)
    analysis->FillNtupleIColumn(col++, photonCounts[i]);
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

  // ---- Scoring plane: charged multiplicity and x-y ----------------------
  const auto* detector = static_cast<const SipmBarDetectorConstruction*>(
      G4RunManager::GetRunManager()->GetUserDetectorConstruction());

  auto& scoringX = runAction->ScoringXBuffer();
  auto& scoringY = runAction->ScoringYBuffer();
  scoringX.clear();
  scoringY.clear();
  G4int chargedMultiplicity = 0;

  if (fScoringHCID >= 0) {
    const auto* scoringHits = static_cast<SipmBarScoringPlaneHitsCollection*>(
        hce->GetHC(fScoringHCID));
    if (scoringHits) {
      for (size_t i = 0; i < scoringHits->GetSize(); ++i) {
        const auto* hit = (*scoringHits)[i];
        if (!hit || hit->GetCharge() == 0.) continue;   // charged only here
        ++chargedMultiplicity;
        if (detector->GetScoringCountTransverse()) {
          scoringX.push_back(hit->GetX() / CLHEP::mm);
          scoringY.push_back(hit->GetY() / CLHEP::mm);
        }
      }
    }
  }
  if (detector->GetScoringCountMultiplicity()) {
    analysis->FillNtupleIColumn(runAction->GetScoringMultiplicityColID(),
                                 chargedMultiplicity);
  }

  // ---- Photon arrival map ------------------------------------------------
  auto& mapTile   = runAction->MapTileBuffer();
  auto& mapBin    = runAction->MapBinBuffer();
  auto& mapBinX   = runAction->MapBinXBuffer();
  auto& mapBinY   = runAction->MapBinYBuffer();
  auto& mapAll    = runAction->MapCountAllBuffer();
  auto& mapWin    = runAction->MapCountWinBuffer();
  auto& mapDirect = runAction->MapCountDirectBuffer();
  auto& mapFirst  = runAction->MapFirstDtBuffer();
  auto& mapMean   = runAction->MapMeanDtBuffer();

  mapTile.clear();  mapBin.clear();   mapBinX.clear();  mapBinY.clear();
  mapAll.clear();   mapWin.clear();   mapDirect.clear();
  mapFirst.clear(); mapMean.clear();

  auto& phX = runAction->PhotonXBuffer();
  auto& phY = runAction->PhotonYBuffer();
  auto& phT = runAction->PhotonDtBuffer();
  auto& phOX = runAction->PhotonOriginXBuffer();
  auto& phOY = runAction->PhotonOriginYBuffer();
  auto& phTile = runAction->PhotonTileBuffer();
  auto& phDir = runAction->PhotonDirectBuffer();
  phX.clear(); phY.clear(); phT.clear();
  phOX.clear(); phOY.clear(); phTile.clear(); phDir.clear();

  if (detector->GetMapEnabled()) {
    G4int mapTotalAll = 0, mapTotalWin = 0;

    if (fMapHCID >= 0) {
      const auto* mapHits = static_cast<SipmBarPhotonMapHitsCollection*>(
          hce->GetHC(fMapHCID));
      if (mapHits) {
        const G4int nBinsX  = detector->GetMapNBinsX();
        const G4double bin  = detector->GetMapBinSize();
        const G4double hx   = detector->GetMapHalfSpanX();
        const G4double hy   = detector->GetMapHalfSpanY();

        for (size_t i = 0; i < mapHits->GetSize(); ++i) {
          const auto* hit = (*mapHits)[i];
          if (!hit) continue;

          const G4int tile = hit->GetTileId();
          mapTotalAll += hit->GetTotalAll();
          mapTotalWin += hit->GetTotalWindow();

          const G4int h2All = runAction->GetMapH2All(tile);
          const G4int h2Win = runAction->GetMapH2Window(tile);

          const auto& cAll = hit->CountAll();
          for (G4int b = 0; b < (G4int)cAll.size(); ++b) {
            if (cAll[b] == 0) continue;   // sparse: skip untouched bins

            const G4int ix = b % nBinsX;
            const G4int iy = b / nBinsX;

            mapTile.push_back(tile);
            mapBin.push_back(b);
            mapBinX.push_back(ix);
            mapBinY.push_back(iy);
            mapAll.push_back(cAll[b]);
            mapWin.push_back(hit->CountWindow()[b]);
            mapDirect.push_back(hit->CountDirect()[b]);
            mapFirst.push_back(hit->FirstDt()[b] / CLHEP::ns);
            mapMean.push_back(hit->MeanDt(b) / CLHEP::ns);

            // Fill the H2 at the bin centre.
            const G4double xc = -hx + (ix + 0.5) * bin;
            const G4double yc = -hy + (iy + 0.5) * bin;
            if (h2All >= 0)
              analysis->FillH2(h2All, xc / CLHEP::mm, yc / CLHEP::mm, cAll[b]);
            if (h2Win >= 0 && hit->CountWindow()[b] > 0)
              analysis->FillH2(h2Win, xc / CLHEP::mm, yc / CLHEP::mm,
                                hit->CountWindow()[b]);
          }

          if (detector->GetMapRecordPositions()) {
            const auto& px = hit->PhotonX();
            for (size_t k = 0; k < px.size(); ++k) {
              phX.push_back(px[k]                / CLHEP::mm);
              phY.push_back(hit->PhotonY()[k]    / CLHEP::mm);
              phT.push_back(hit->PhotonDt()[k]   / CLHEP::ns);
              phOX.push_back(hit->OriginX()[k]   / CLHEP::mm);
              phOY.push_back(hit->OriginY()[k]   / CLHEP::mm);
              phTile.push_back(tile);
              phDir.push_back(hit->PhotonDirect()[k]);
            }
          }
        }
      }
    }

    analysis->FillNtupleIColumn(runAction->GetMapTotalAllColID(), mapTotalAll);
    analysis->FillNtupleIColumn(runAction->GetMapTotalWindowColID(),
                                 mapTotalWin);
  }

  analysis->AddNtupleRow();
}