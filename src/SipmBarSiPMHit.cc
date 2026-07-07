#include "SipmBarSiPMHit.hh"

#include <G4SystemOfUnits.hh>

#include <algorithm>
#include <cfloat>

G4ThreadLocal G4Allocator<SipmBarSiPMHit>* SipmBarSiPMHitAllocator = nullptr;

SipmBarSiPMHit::SipmBarSiPMHit()
  : G4VHit()
{
  Reset();
}

SipmBarSiPMHit::SipmBarSiPMHit(G4int id)
  : SipmBarSiPMHit()
{
  fId = id;
}

void SipmBarSiPMHit::Reset()
{
  fPhotonCount        = 0;
  fAccumulatedCharge  = 0.;
  fFirstHitTime       = 1e30;
  fLastHitTime        = 0.;
  fDirectPhotons      = 0;
  fReflectedPhotons   = 0;
  fSumWavelength      = 0.;
  fSumPDE             = 0.;
  fSumReflections     = 0;
  fMaxReflections     = 0;
  fSumScatters        = 0;
  fMaxScatters        = 0;
  fDirectScattered    = 0;
  fReflectedScattered = 0;
  fFirstDirectGlobal    = 1e30;
  fFirstDirectLocal     = 1e30;
  fFirstReflectedGlobal = 1e30;
  fFirstReflectedLocal  = 1e30;
  fDirectTR.clear();
  fReflectedTR.clear();
}

void SipmBarSiPMHit::AddPhoton(G4double globalT, G4double localT,
                               G4double pathLen, G4double gain,
                               G4int nReflections, G4int nScatters,
                               G4double wavelength_nm, G4double pde)
{
  ++fPhotonCount;
  fAccumulatedCharge += gain * CLHEP::eplus;

  fFirstHitTime   = std::min(fFirstHitTime, globalT);
  fLastHitTime    = std::max(fLastHitTime,  globalT);
  fSumWavelength += wavelength_nm;
  fSumPDE        += pde;

  fSumReflections += nReflections;
  if (nReflections > fMaxReflections) fMaxReflections = nReflections;

  fSumScatters += nScatters;
  if (nScatters > fMaxScatters) fMaxScatters = nScatters;

  const PhotonRec rec{globalT, localT, pathLen, nScatters};
  if (nReflections == 0) {
    ++fDirectPhotons;
    if (nScatters > 0) ++fDirectScattered;
    // Pick the first DIRECT photon to ARRIVE (smallest global time), and
    // record ITS local (flight) time.
    if (globalT < fFirstDirectGlobal) {
      fFirstDirectGlobal = globalT;
      fFirstDirectLocal  = localT;
    }
    fDirectTR.push_back(rec);
  } else {
    ++fReflectedPhotons;
    if (nScatters > 0) ++fReflectedScattered;
    // Same for the first REFLECTED photon to arrive.
    if (globalT < fFirstReflectedGlobal) {
      fFirstReflectedGlobal = globalT;
      fFirstReflectedLocal  = localT;
    }
    fReflectedTR.push_back(rec);
  }
}

namespace {

enum class Field { Global, Local, Path };

std::vector<SipmBarSiPMHit::PhotonRec>
SortedByArrival(std::vector<SipmBarSiPMHit::PhotonRec> v)
{
  std::sort(v.begin(), v.end(),
            [](const SipmBarSiPMHit::PhotonRec& a,
               const SipmBarSiPMHit::PhotonRec& b)
            { return a.global < b.global; });
  return v;
}

// First N photons by ARRIVAL (global);
std::vector<G4double>
FirstNField(std::vector<SipmBarSiPMHit::PhotonRec> pool, G4int N, Field f)
{
  const auto v = SortedByArrival(std::move(pool));
  const G4int m = std::min<G4int>(N, static_cast<G4int>(v.size()));
  std::vector<G4double> out;
  out.reserve(m);
  for (G4int k = 0; k < m; ++k) {
    const auto& r = v[k];
    out.push_back(f == Field::Global ? r.global
                : f == Field::Local  ? r.local
                                     : r.path);
  }
  return out;
}

} 

std::vector<SipmBarSiPMHit::PhotonRec> SipmBarSiPMHit::MergedTR() const
{
  std::vector<PhotonRec> v;
  v.reserve(fDirectTR.size() + fReflectedTR.size());
  v.insert(v.end(), fDirectTR.begin(),    fDirectTR.end());
  v.insert(v.end(), fReflectedTR.begin(), fReflectedTR.end());
  return v;
}

std::vector<G4double> SipmBarSiPMHit::GetSortedAllTimes() const
{
  std::vector<G4double> v;
  v.reserve(fDirectTR.size() + fReflectedTR.size());
  for (const auto& r : fDirectTR)    v.push_back(r.global);
  for (const auto& r : fReflectedTR) v.push_back(r.global);
  std::sort(v.begin(), v.end());
  return v;
}

// ---- first-N: any / direct / reflected, each global / local / path -------
std::vector<G4double> SipmBarSiPMHit::GetFirstNGlobal(G4int N) const
{ return FirstNField(MergedTR(), N, Field::Global); }
std::vector<G4double> SipmBarSiPMHit::GetFirstNLocal(G4int N) const
{ return FirstNField(MergedTR(), N, Field::Local); }
std::vector<G4double> SipmBarSiPMHit::GetFirstNPath(G4int N) const
{ return FirstNField(MergedTR(), N, Field::Path); }

std::vector<G4double> SipmBarSiPMHit::GetFirstNDirectGlobal(G4int N) const
{ return FirstNField(fDirectTR, N, Field::Global); }
std::vector<G4double> SipmBarSiPMHit::GetFirstNDirectLocal(G4int N) const
{ return FirstNField(fDirectTR, N, Field::Local); }
std::vector<G4double> SipmBarSiPMHit::GetFirstNDirectPath(G4int N) const
{ return FirstNField(fDirectTR, N, Field::Path); }

std::vector<G4double> SipmBarSiPMHit::GetFirstNReflectedGlobal(G4int N) const
{ return FirstNField(fReflectedTR, N, Field::Global); }
std::vector<G4double> SipmBarSiPMHit::GetFirstNReflectedLocal(G4int N) const
{ return FirstNField(fReflectedTR, N, Field::Local); }
std::vector<G4double> SipmBarSiPMHit::GetFirstNReflectedPath(G4int N) const
{ return FirstNField(fReflectedTR, N, Field::Path); }

void* SipmBarSiPMHit::operator new(size_t)
{
  if (!SipmBarSiPMHitAllocator)
    SipmBarSiPMHitAllocator = new G4Allocator<SipmBarSiPMHit>;
  return SipmBarSiPMHitAllocator->MallocSingle();
}

void SipmBarSiPMHit::operator delete(void* hit)
{
  SipmBarSiPMHitAllocator->FreeSingle(static_cast<SipmBarSiPMHit*>(hit));
}