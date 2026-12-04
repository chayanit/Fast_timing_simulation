#include "SipmBarPhotonMapHit.hh"

#include <G4SystemOfUnits.hh>

#include <algorithm>
#include <limits>

G4ThreadLocal G4Allocator<SipmBarPhotonMapHit>* SipmBarPhotonMapHitAllocator = nullptr;

namespace {
constexpr G4double kNoTime = 1.e30;
}

SipmBarPhotonMapHit::SipmBarPhotonMapHit()
  : G4VHit()
{}

SipmBarPhotonMapHit::SipmBarPhotonMapHit(G4int tileId, G4int nBins)
  : G4VHit(), fTileId(tileId)
{
  fCountAll.assign(nBins, 0);
  fCountWindow.assign(nBins, 0);
  fCountDirect.assign(nBins, 0);
  fFirstDt.assign(nBins, kNoTime);
  fSumDt.assign(nBins, 0.);
}

// Clears all counts and records.
void SipmBarPhotonMapHit::Reset()
{
  fTotalAll    = 0;
  fTotalWindow = 0;
  std::fill(fCountAll.begin(),    fCountAll.end(),    0);
  std::fill(fCountWindow.begin(), fCountWindow.end(), 0);
  std::fill(fCountDirect.begin(), fCountDirect.end(), 0);
  std::fill(fFirstDt.begin(),     fFirstDt.end(),     kNoTime);
  std::fill(fSumDt.begin(),       fSumDt.end(),       0.);
  fPhotonX.clear(); fPhotonY.clear(); fPhotonDt.clear();
  fOriginX.clear(); fOriginY.clear(); fPhotonDirect.clear();
}

void SipmBarPhotonMapHit::Add(G4int bin, G4double dt,
                              G4bool inWindow, G4bool direct)
{
  if (bin < 0 || bin >= static_cast<G4int>(fCountAll.size())) return;

  ++fCountAll[bin];
  ++fTotalAll;
  fSumDt[bin] += dt;
  if (dt < fFirstDt[bin]) fFirstDt[bin] = dt;

  if (direct)   ++fCountDirect[bin];
  if (inWindow) { ++fCountWindow[bin]; ++fTotalWindow; }
}

void SipmBarPhotonMapHit::AddRecord(G4double x, G4double y, G4double dt,
                                    G4double originX, G4double originY,
                                    G4bool direct)
{
  fPhotonX.push_back(x);
  fPhotonY.push_back(y);
  fPhotonDt.push_back(dt);
  fOriginX.push_back(originX);
  fOriginY.push_back(originY);
  fPhotonDirect.push_back(direct ? 1 : 0);
}

G4double SipmBarPhotonMapHit::MeanDt(G4int bin) const
{
  if (bin < 0 || bin >= static_cast<G4int>(fCountAll.size())) return kNoTime;
  if (fCountAll[bin] == 0) return kNoTime;
  return fSumDt[bin] / static_cast<G4double>(fCountAll[bin]);
}

void SipmBarPhotonMapHit::Print()
{
  G4cout << "SipmBarPhotonMapHit: tile " << fTileId
         << "  bins " << fCountAll.size()
         << "  arrivals " << fTotalAll
         << "  in-window " << fTotalWindow << G4endl;
}

void* SipmBarPhotonMapHit::operator new(size_t)
{
  if (!SipmBarPhotonMapHitAllocator)
    SipmBarPhotonMapHitAllocator = new G4Allocator<SipmBarPhotonMapHit>;
  return SipmBarPhotonMapHitAllocator->MallocSingle();
}

void SipmBarPhotonMapHit::operator delete(void* hit)
{
  SipmBarPhotonMapHitAllocator->FreeSingle(
      static_cast<SipmBarPhotonMapHit*>(hit));
}
