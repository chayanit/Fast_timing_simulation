#include "SipmBarRunAction.hh"
#include "SipmBarProgress.hh"
#include "SipmBarDetectorConstruction.hh"

#include <G4AnalysisManager.hh>
#include <G4Run.hh>
#include <G4SystemOfUnits.hh>
#include <G4Threading.hh>

#include <string>
#include <vector>

// Books every ntuple column and the map histograms.
SipmBarRunAction::SipmBarRunAction(
    const SipmBarDetectorConstruction* detector)
  : G4UserRunAction(),
    fDetector(detector),
    fSipmCount(detector->GetSipmCount())
{
  auto* analysis = G4AnalysisManager::Instance();
  analysis->SetDefaultFileType("root");
  analysis->SetFileName("sipm_bar");
  analysis->SetVerboseLevel(0);

  analysis->CreateNtuple("sipm", "SiPM response");

  // Columns 0..7: event summary (detected photons only, no electronics).
  analysis->CreateNtupleDColumn("impactX_mm");        // 0
  analysis->CreateNtupleDColumn("impactY_mm");        // 1
  analysis->CreateNtupleDColumn("startZ_mm");         // 2
  analysis->CreateNtupleIColumn("totalPhotons");      // 3
  analysis->CreateNtupleIColumn("totalDirect");       // 4
  analysis->CreateNtupleIColumn("totalReflected");    // 5
  analysis->CreateNtupleDColumn("meanReflections");   // 6
  analysis->CreateNtupleIColumn("producedPhotons");   // 7

  for (G4int i = 0; i < fSipmCount; ++i) {
    auto s = std::to_string(i);
    analysis->CreateNtupleIColumn("sipm" + s + "_photons");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    auto s = std::to_string(i);
    analysis->CreateNtupleDColumn("sipm" + s + "_firstTime_ns");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    auto s = std::to_string(i);
    analysis->CreateNtupleIColumn("sipm" + s + "_directPhotons");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    auto s = std::to_string(i);
    analysis->CreateNtupleIColumn("sipm" + s + "_reflectedPhotons");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleDColumn("sipm" + std::to_string(i) + "_meanWavelength_nm");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleDColumn("sipm" + std::to_string(i) + "_meanPDE");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleDColumn("sipm" + std::to_string(i) + "_meanReflections");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleIColumn("sipm" + std::to_string(i) + "_maxReflections");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleDColumn("sipm" + std::to_string(i) + "_firstDirectTime_ns");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleDColumn("sipm" + std::to_string(i) + "_firstReflectedTime_ns");
  }

  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleDColumn("sipm" + std::to_string(i) + "_meanScatters");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleIColumn("sipm" + std::to_string(i) + "_maxScatters");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleIColumn("sipm" + std::to_string(i) + "_directScattered");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleIColumn("sipm" + std::to_string(i) + "_reflectedScattered");
  }

  // ---- All photon arrival times (vector per SiPM) --------------------
  fAllPhotonTimes.assign(fSipmCount, std::vector<double>());
  for (G4int i = 0; i < fSipmCount; ++i) {
    analysis->CreateNtupleDColumn(
        "sipm" + std::to_string(i) + "_photonTimes_ns",
        fAllPhotonTimes[i]);
  }

  // ---- First 5/10/15 photons by arrival (vector columns) -----------------
  {
    const G4int kNvals[3] = {5, 10, 15};
    const auto initBuf = [&](std::vector<std::vector<std::vector<double>>>& b) {
      b.assign(3, std::vector<std::vector<double>>(fSipmCount, std::vector<double>()));
    };
    initBuf(fFirstNGlobal);          initBuf(fFirstNLocal);          initBuf(fFirstNPath);
    initBuf(fFirstNDirectGlobal);    initBuf(fFirstNDirectLocal);    initBuf(fFirstNDirectPath);
    initBuf(fFirstNReflectedGlobal); initBuf(fFirstNReflectedLocal); initBuf(fFirstNReflectedPath);

    for (G4int nIdx = 0; nIdx < 3; ++nIdx) {
      const std::string N = std::to_string(kNvals[nIdx]);
      for (G4int i = 0; i < fSipmCount; ++i) {
        const std::string s = std::to_string(i);
        const std::string base = "sipm" + s + "_first" + N;
        analysis->CreateNtupleDColumn(base + "_global_ns",            fFirstNGlobal[nIdx][i]);
        analysis->CreateNtupleDColumn(base + "_local_ns",             fFirstNLocal[nIdx][i]);
        analysis->CreateNtupleDColumn(base + "_path_mm",              fFirstNPath[nIdx][i]);
        analysis->CreateNtupleDColumn(base + "_direct_global_ns",     fFirstNDirectGlobal[nIdx][i]);
        analysis->CreateNtupleDColumn(base + "_direct_local_ns",      fFirstNDirectLocal[nIdx][i]);
        analysis->CreateNtupleDColumn(base + "_direct_path_mm",       fFirstNDirectPath[nIdx][i]);
        analysis->CreateNtupleDColumn(base + "_reflected_global_ns",  fFirstNReflectedGlobal[nIdx][i]);
        analysis->CreateNtupleDColumn(base + "_reflected_local_ns",   fFirstNReflectedLocal[nIdx][i]);
        analysis->CreateNtupleDColumn(base + "_reflected_path_mm",    fFirstNReflectedPath[nIdx][i]);
      }
    }
  }

  // ---- Columns below keep their index from the return value ----------
  // Book new columns only here: EventAction fills the per-SiPM columns
  // above by position.
  fMapNPrimariesColID = analysis->CreateNtupleIColumn("nPrimaries");

  fScoringMultiplicityColID =
      analysis->CreateNtupleIColumn("scoringChargedMultiplicity");
  analysis->CreateNtupleDColumn("scoringX_mm", fScoringX);
  analysis->CreateNtupleDColumn("scoringY_mm", fScoringY);

  // ---- Photon arrival map ------------------------------------------------
  if (fDetector->GetMapEnabled()) {
    fMapTotalAllColID    = analysis->CreateNtupleIColumn("mapTotalAll");
    fMapTotalWindowColID = analysis->CreateNtupleIColumn("mapTotalWindow");

    // One entry per (tile, bin) that received light this event.
    analysis->CreateNtupleIColumn("mapTile",        fMapTile);
    analysis->CreateNtupleIColumn("mapBin",         fMapBin);
    analysis->CreateNtupleIColumn("mapBinX",        fMapBinX);
    analysis->CreateNtupleIColumn("mapBinY",        fMapBinY);
    analysis->CreateNtupleIColumn("mapCountAll",    fMapCountAll);
    analysis->CreateNtupleIColumn("mapCountWindow", fMapCountWin);
    analysis->CreateNtupleIColumn("mapCountDirect", fMapCountDirect);
    analysis->CreateNtupleDColumn("mapFirstDt_ns",  fMapFirstDt);
    analysis->CreateNtupleDColumn("mapMeanDt_ns",   fMapMeanDt);

    if (fDetector->GetMapRecordPositions()) {
      // One entry per recorded arrival (tile-local x, y) and the impact
      // point of the muon that made the photon.
      analysis->CreateNtupleDColumn("photonX_mm",       fPhotonX);
      analysis->CreateNtupleDColumn("photonY_mm",       fPhotonY);
      analysis->CreateNtupleDColumn("photonDt_ns",      fPhotonDt);
      analysis->CreateNtupleDColumn("photonOriginX_mm", fPhotonOriginX);
      analysis->CreateNtupleDColumn("photonOriginY_mm", fPhotonOriginY);
      analysis->CreateNtupleIColumn("photonTile",       fPhotonTile);
      analysis->CreateNtupleIColumn("photonDirect",     fPhotonDirect);
    }
  }

  analysis->FinishNtuple();

  // ---- Photon wavelength spectra summed over the run, 1 nm bins ---------
  //   lambdaProduced: every optical photon created (OpWLS re-emissions not
  //                   counted, as for producedPhotons)
  //   lambdaAtSiPM:   photons entering a SiPM active area, before the PDE
  //   lambdaDetected: photons accepted by the PDE (the p.e.)
  analysis->CreateH1("lambdaProduced",
      "Produced optical photons; wavelength [nm]; photons / nm",
      400, 300., 700.);
  analysis->CreateH1("lambdaAtSiPM",
      "Photons reaching the SiPM active area; wavelength [nm]; photons / nm",
      400, 300., 700.);
  analysis->CreateH1("lambdaDetected",
      "Detected photons (after PDE); wavelength [nm]; photons / nm",
      400, 300., 700.);

  // ---- Photon maps summed over the run (two H2 per tile) ----------------
  if (fDetector->GetMapEnabled()) {
    const G4int nTiles = fDetector->GetMapTileCount();
    const G4double hx  = fDetector->GetMapHalfSpanX() / CLHEP::mm;
    const G4double hy  = fDetector->GetMapHalfSpanY() / CLHEP::mm;
    const G4int    nx  = fDetector->GetMapNBinsX();
    const G4int    ny  = fDetector->GetMapNBinsY();

    fMapH2All.resize(nTiles, -1);
    fMapH2Window.resize(nTiles, -1);

    for (G4int t = 0; t < nTiles; ++t) {
      const std::string s = std::to_string(t);
      fMapH2All[t] = analysis->CreateH2(
          "mapAll_tile" + s,
          "Photon arrivals, tile " + s + " (all times); x [mm]; y [mm]",
          nx, -hx, hx, ny, -hy, hy);
      fMapH2Window[t] = analysis->CreateH2(
          "mapWin_tile" + s,
          "Photon arrivals, tile " + s + " (within window); x [mm]; y [mm]",
          nx, -hx, hx, ny, -hy, hy);
    }
  }
}

G4int SipmBarRunAction::GetMapH2All(G4int tile) const
{
  return (tile >= 0 && tile < (G4int)fMapH2All.size()) ? fMapH2All[tile] : -1;
}

G4int SipmBarRunAction::GetMapH2Window(G4int tile) const
{
  return (tile >= 0 && tile < (G4int)fMapH2Window.size())
       ? fMapH2Window[tile] : -1;
}

SipmBarRunAction::~SipmBarRunAction()
{
}

void SipmBarRunAction::BeginOfRunAction(const G4Run* aRun)
{
  auto* analysis = G4AnalysisManager::Instance();
  analysis->OpenFile();

  // Progress bar on the master thread.
  if (G4Threading::IsMasterThread())
    SipmProgress::Begin(aRun->GetNumberOfEventToBeProcessed());
}

void SipmBarRunAction::EndOfRunAction(const G4Run*)
{
  if (G4Threading::IsMasterThread())
    SipmProgress::End();

  auto* analysis = G4AnalysisManager::Instance();
  analysis->Write();
  analysis->CloseFile();
}