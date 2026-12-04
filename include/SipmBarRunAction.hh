#pragma once

#include <G4UserRunAction.hh>
#include <globals.hh>
#include <vector>

class SipmBarDetectorConstruction;

// Books the output ntuple "sipm" and the photon-map histograms, and
// opens/writes the ROOT file (sipm_bar_t<N>.root per thread).
class SipmBarRunAction : public G4UserRunAction
{
public:
  explicit SipmBarRunAction(const SipmBarDetectorConstruction* detector);
  ~SipmBarRunAction() override;

  void BeginOfRunAction(const G4Run* run) override;
  void EndOfRunAction(const G4Run* run) override;

  // All detected photon arrival times, one vector per SiPM (photonTimes_ns).
  std::vector<std::vector<double>>& AllPhotonTimeBuffers()
    { return fAllPhotonTimes; }

  // ---- First 5/10/15 photons to arrive at each SiPM ---------------------
  // For all / direct / reflected photons: arrival time, flight time and
  // path length. Layout [nIdx][sipm][values], nIdx 0, 1, 2 = 5, 10, 15.
  std::vector<std::vector<std::vector<double>>>& FirstNGlobalBuffers()          { return fFirstNGlobal; }
  std::vector<std::vector<std::vector<double>>>& FirstNLocalBuffers()           { return fFirstNLocal; }
  std::vector<std::vector<std::vector<double>>>& FirstNPathBuffers()            { return fFirstNPath; }
  std::vector<std::vector<std::vector<double>>>& FirstNDirectGlobalBuffers()    { return fFirstNDirectGlobal; }
  std::vector<std::vector<std::vector<double>>>& FirstNDirectLocalBuffers()     { return fFirstNDirectLocal; }
  std::vector<std::vector<std::vector<double>>>& FirstNDirectPathBuffers()      { return fFirstNDirectPath; }
  std::vector<std::vector<std::vector<double>>>& FirstNReflectedGlobalBuffers() { return fFirstNReflectedGlobal; }
  std::vector<std::vector<std::vector<double>>>& FirstNReflectedLocalBuffers()  { return fFirstNReflectedLocal; }
  std::vector<std::vector<std::vector<double>>>& FirstNReflectedPathBuffers()   { return fFirstNReflectedPath; }

  // ---- Scoring plane behind the tungsten ---------------------------------
  G4int GetScoringMultiplicityColID() const { return fScoringMultiplicityColID; }
  std::vector<double>& ScoringXBuffer() { return fScoringX; }
  std::vector<double>& ScoringYBuffer() { return fScoringY; }

  // ---- Photon arrival map (sparse: one entry per bin hit this event) -----
  G4int GetMapNPrimariesColID()  const { return fMapNPrimariesColID; }
  G4int GetMapTotalAllColID()    const { return fMapTotalAllColID; }
  G4int GetMapTotalWindowColID() const { return fMapTotalWindowColID; }

  std::vector<int>&    MapTileBuffer()       { return fMapTile; }
  std::vector<int>&    MapBinBuffer()        { return fMapBin; }
  std::vector<int>&    MapBinXBuffer()       { return fMapBinX; }
  std::vector<int>&    MapBinYBuffer()       { return fMapBinY; }
  std::vector<int>&    MapCountAllBuffer()   { return fMapCountAll; }
  std::vector<int>&    MapCountWinBuffer()   { return fMapCountWin; }
  std::vector<int>&    MapCountDirectBuffer(){ return fMapCountDirect; }
  std::vector<double>& MapFirstDtBuffer()    { return fMapFirstDt; }
  std::vector<double>& MapMeanDtBuffer()     { return fMapMeanDt; }

  // Raw un-binned arrivals (/sipm/map/recordPositions)
  std::vector<double>& PhotonXBuffer()      { return fPhotonX; }
  std::vector<double>& PhotonYBuffer()      { return fPhotonY; }
  std::vector<double>& PhotonDtBuffer()     { return fPhotonDt; }
  std::vector<double>& PhotonOriginXBuffer(){ return fPhotonOriginX; }
  std::vector<double>& PhotonOriginYBuffer(){ return fPhotonOriginY; }
  std::vector<int>&    PhotonTileBuffer()   { return fPhotonTile; }
  std::vector<int>&    PhotonDirectBuffer() { return fPhotonDirect; }

  // Accumulated 2-D maps, one pair (all-time / in-window) per tile.
  G4int GetMapH2All(G4int tile)    const;
  G4int GetMapH2Window(G4int tile) const;

private:
  const SipmBarDetectorConstruction* fDetector;
  G4int fSipmCount;

  G4int fMapNPrimariesColID  = -1;
  G4int fMapTotalAllColID    = -1;
  G4int fMapTotalWindowColID = -1;

  std::vector<int>    fMapTile;
  std::vector<int>    fMapBin;
  std::vector<int>    fMapBinX;
  std::vector<int>    fMapBinY;
  std::vector<int>    fMapCountAll;
  std::vector<int>    fMapCountWin;
  std::vector<int>    fMapCountDirect;
  std::vector<double> fMapFirstDt;
  std::vector<double> fMapMeanDt;

  std::vector<double> fPhotonX, fPhotonY, fPhotonDt;
  std::vector<double> fPhotonOriginX, fPhotonOriginY;
  std::vector<int>    fPhotonTile, fPhotonDirect;

  std::vector<G4int> fMapH2All;
  std::vector<G4int> fMapH2Window;

  G4int fScoringMultiplicityColID = -1;
  std::vector<double> fScoringX;  // (x,y) of every charged crossing this event
  std::vector<double> fScoringY;

  std::vector<std::vector<double>> fAllPhotonTimes;  // [sipm][times]

  std::vector<std::vector<std::vector<double>>> fFirstNGlobal;
  std::vector<std::vector<std::vector<double>>> fFirstNLocal;
  std::vector<std::vector<std::vector<double>>> fFirstNPath;
  std::vector<std::vector<std::vector<double>>> fFirstNDirectGlobal;
  std::vector<std::vector<std::vector<double>>> fFirstNDirectLocal;
  std::vector<std::vector<std::vector<double>>> fFirstNDirectPath;
  std::vector<std::vector<std::vector<double>>> fFirstNReflectedGlobal;
  std::vector<std::vector<std::vector<double>>> fFirstNReflectedLocal;
  std::vector<std::vector<std::vector<double>>> fFirstNReflectedPath;
};