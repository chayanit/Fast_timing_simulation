#pragma once

#include <G4Allocator.hh>
#include <G4THitsCollection.hh>
#include <G4VHit.hh>

#include <vector>

// Binned photon arrival map of one tile for one event (one hit per tile,
// not per photon). Bins are row-major: bin = iy * nBinsX + ix. "dt" is the
// arrival time since the primary entered this tile.
class SipmBarPhotonMapHit : public G4VHit
{
public:
  SipmBarPhotonMapHit();
  SipmBarPhotonMapHit(G4int tileId, G4int nBins);
  ~SipmBarPhotonMapHit() override = default;
  SipmBarPhotonMapHit(const SipmBarPhotonMapHit&) = default;
  SipmBarPhotonMapHit& operator=(const SipmBarPhotonMapHit&) = default;

  void Reset();

  // Adds one arrival at the top face (direct = no reflection so far).
  void Add(G4int bin, G4double dt, G4bool inWindow, G4bool direct);

  // Keeps one un-binned arrival and the impact point of its muon
  // (/sipm/map/recordPositions, thinned by positionPrescale).
  void AddRecord(G4double x, G4double y, G4double dt,
                 G4double originX, G4double originY, G4bool direct);

  const std::vector<double>& PhotonX()  const { return fPhotonX; }
  const std::vector<double>& PhotonY()  const { return fPhotonY; }
  const std::vector<double>& PhotonDt() const { return fPhotonDt; }
  const std::vector<double>& OriginX()  const { return fOriginX; }
  const std::vector<double>& OriginY()  const { return fOriginY; }
  const std::vector<int>&    PhotonDirect() const { return fPhotonDirect; }

  G4int GetTileId() const { return fTileId; }
  G4int GetNBins()  const { return static_cast<G4int>(fCountAll.size()); }

  G4int GetTotalAll()    const { return fTotalAll; }
  G4int GetTotalWindow() const { return fTotalWindow; }

  const std::vector<G4int>&    CountAll()    const { return fCountAll; }
  const std::vector<G4int>&    CountWindow() const { return fCountWindow; }
  const std::vector<G4int>&    CountDirect() const { return fCountDirect; }
  const std::vector<G4double>& FirstDt()     const { return fFirstDt; }
  const std::vector<G4double>& SumDt()       const { return fSumDt; }

  // Mean arrival time in a bin, or a large sentinel if the bin is empty.
  G4double MeanDt(G4int bin) const;

  void Print() override;

  void* operator new(size_t);
  void  operator delete(void* hit);

private:
  G4int fTileId      = -1;
  G4int fTotalAll    = 0;
  G4int fTotalWindow = 0;

  std::vector<G4int>    fCountAll;      // all arrivals, any time
  std::vector<G4int>    fCountWindow;   // arrivals with dt <= window
  std::vector<G4int>    fCountDirect;   // subset of fCountAll with 0 reflections
  std::vector<G4double> fFirstDt;       // earliest dt seen in the bin
  std::vector<G4double> fSumDt;         // running sum of dt, for the mean

  std::vector<double> fPhotonX, fPhotonY, fPhotonDt;
  std::vector<double> fOriginX, fOriginY;
  std::vector<int>    fPhotonDirect;
};

using SipmBarPhotonMapHitsCollection = G4THitsCollection<SipmBarPhotonMapHit>;

extern G4ThreadLocal G4Allocator<SipmBarPhotonMapHit>* SipmBarPhotonMapHitAllocator;
