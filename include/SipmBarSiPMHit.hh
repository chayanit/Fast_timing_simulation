#pragma once

#include <G4Allocator.hh>
#include <G4THitsCollection.hh>
#include <G4VHit.hh>

#include <vector>

class SipmBarSiPMHit : public G4VHit
{
public:
  // One detected photon: global arrival time, local (flight) time, and the
  // total path length it travelled to reach this SiPM.
  struct PhotonRec {
    G4double global = 0.;   // arrival time on the shared event clock
    G4double local  = 0.;   // time since the photon's own production
    G4double path   = 0.;   // track length travelled (production -> SiPM)
  };

  SipmBarSiPMHit();
  explicit SipmBarSiPMHit(G4int id);
  ~SipmBarSiPMHit() override = default;
  SipmBarSiPMHit(const SipmBarSiPMHit& right) = default;
  SipmBarSiPMHit& operator=(const SipmBarSiPMHit& right) = default;

  void  SetId(G4int id) { fId = id; }
  G4int GetId() const   { return fId; }

  // Record one detected (post-PDE) photon.
  //   globalT  = global arrival time (ranking key for "first").
  //   localT   = local time = time since the photon's own production.
  //   pathLen  = total track length travelled to reach the SiPM.
  void AddPhoton(G4double globalT, G4double localT, G4double pathLen,
                 G4double gain, G4int nReflections,
                 G4double wavelength_nm, G4double pde);

  G4double GetMeanWavelength() const
  { return (fPhotonCount > 0) ? fSumWavelength / fPhotonCount : 0.; }
  G4double GetMeanPDE() const
  { return (fPhotonCount > 0) ? fSumPDE / fPhotonCount : 0.; }

  G4int    GetPhotonCount()          const { return fPhotonCount; }
  G4double GetAccumulatedCharge()    const { return fAccumulatedCharge; }
  G4double GetFirstHitTime()         const { return fFirstHitTime; }
  G4double GetLastHitTime()          const { return fLastHitTime; }
  G4int    GetDirectPhotonCount()    const { return fDirectPhotons; }
  G4int    GetReflectedPhotonCount() const { return fReflectedPhotons; }

  G4double GetMeanReflections() const
  { return (fPhotonCount > 0)
         ? static_cast<G4double>(fSumReflections) / fPhotonCount : 0.; }
  G4int    GetMaxReflections() const { return fMaxReflections; }
  G4int    GetSumReflections() const { return fSumReflections; }

  // LOCAL (flight) time of the earliest-ARRIVING photon in each pool. The
  // photon is selected by global arrival time (first to reach the SiPM), but
  // the value returned is that photon's own time-of-flight. 1e30 if none.
  G4double GetFirstDirectTime()    const { return fFirstDirectLocal; }
  G4double GetFirstReflectedTime() const { return fFirstReflectedLocal; }

  // All detected photon GLOBAL arrival times, sorted (feeds photonTimes_ns).
  std::vector<G4double> GetSortedAllTimes() const;

  // ---- First-N BY ARRIVAL (global): global / local / path --------------
  // First N photons to ARRIVE in the chosen pool (any / direct / reflected),
  // returning -- for the SAME photons, in arrival order -- their global
  // arrival times, local (flight) times, or path lengths. Index k is the
  // k-th-arriving photon across all three views.
  std::vector<G4double> GetFirstNGlobal(G4int N) const;
  std::vector<G4double> GetFirstNLocal (G4int N) const;
  std::vector<G4double> GetFirstNPath  (G4int N) const;
  std::vector<G4double> GetFirstNDirectGlobal(G4int N) const;
  std::vector<G4double> GetFirstNDirectLocal (G4int N) const;
  std::vector<G4double> GetFirstNDirectPath  (G4int N) const;
  std::vector<G4double> GetFirstNReflectedGlobal(G4int N) const;
  std::vector<G4double> GetFirstNReflectedLocal (G4int N) const;
  std::vector<G4double> GetFirstNReflectedPath  (G4int N) const;

  void Reset();

  void* operator new(size_t);
  void  operator delete(void* hit);

private:
  std::vector<PhotonRec> MergedTR() const;   // direct + reflected combined

  G4int    fId                = -1;
  G4int    fPhotonCount       = 0;
  G4double fAccumulatedCharge = 0.;
  G4double fFirstHitTime      = 1e30;
  G4double fLastHitTime       = 0.;
  G4int    fDirectPhotons     = 0;
  G4int    fReflectedPhotons  = 0;
  G4double fSumWavelength     = 0.;
  G4double fSumPDE            = 0.;

  G4int    fSumReflections     = 0;
  G4int    fMaxReflections     = 0;
  // For each pool: fFirst*Global = earliest GLOBAL arrival time seen so far
  // (used only to pick the first-arriving photon); fFirst*Local = that
  // photon's LOCAL (flight) time, which is what GetFirst*Time() reports.
  G4double fFirstDirectGlobal    = 1e30;
  G4double fFirstDirectLocal     = 1e30;
  G4double fFirstReflectedGlobal = 1e30;
  G4double fFirstReflectedLocal  = 1e30;

  // Per-photon records, split by type. Cleared by Reset().
  std::vector<PhotonRec> fDirectTR;
  std::vector<PhotonRec> fReflectedTR;
};

using SipmBarSiPMHitsCollection = G4THitsCollection<SipmBarSiPMHit>;

extern G4ThreadLocal G4Allocator<SipmBarSiPMHit>* SipmBarSiPMHitAllocator;