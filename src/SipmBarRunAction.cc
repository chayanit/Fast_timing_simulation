#include "SipmBarRunAction.hh"
#include "SipmBarProgress.hh"

#include <G4AnalysisManager.hh>
#include <G4Run.hh>
#include <G4SystemOfUnits.hh>
#include <G4Threading.hh>

#include <string>
#include <vector>

SipmBarRunAction::SipmBarRunAction(G4int sipmCount)
  : G4UserRunAction(), fSipmCount(sipmCount)
{
  auto* analysis = G4AnalysisManager::Instance();
  analysis->SetDefaultFileType("root");
  analysis->SetFileName("sipm_bar");
  analysis->SetVerboseLevel(0);

  analysis->CreateNtuple("sipm", "SiPM response");

  // Columns 0..8: global event info
  analysis->CreateNtupleDColumn("impactX_mm");        // 0
  analysis->CreateNtupleDColumn("impactY_mm");        // 1
  analysis->CreateNtupleDColumn("startZ_mm");         // 2
  analysis->CreateNtupleIColumn("totalPhotons");      // 3  
  analysis->CreateNtupleDColumn("totalCharge_pC");    // 4
  analysis->CreateNtupleIColumn("totalDirect");       // 5
  analysis->CreateNtupleIColumn("totalReflected");    // 6
  analysis->CreateNtupleDColumn("meanReflections");   // 7
  analysis->CreateNtupleIColumn("producedPhotons");   // 8  

  for (G4int i = 0; i < fSipmCount; ++i) {
    auto s = std::to_string(i);
    analysis->CreateNtupleIColumn("sipm" + s + "_photons");
  }
  for (G4int i = 0; i < fSipmCount; ++i) {
    auto s = std::to_string(i);
    analysis->CreateNtupleDColumn("sipm" + s + "_charge_pC");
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

  // ---- First-N BY ARRIVAL: global / local / path, any/direct/reflected
  // global_ns and local_ns in ns; path_mm in mm. Vector columns (bound by
  // buffer), so order here does not affect the positional scalar fills.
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

  analysis->FinishNtuple();
}

SipmBarRunAction::~SipmBarRunAction()
{
}

void SipmBarRunAction::BeginOfRunAction(const G4Run* aRun)
{
  auto* analysis = G4AnalysisManager::Instance();
  analysis->OpenFile();

  // Master thread sets up the progress bar with the total event count.
  // (In serial mode IsMasterThread() is also true.)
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