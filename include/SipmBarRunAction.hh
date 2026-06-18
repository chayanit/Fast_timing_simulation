#pragma once

#include <G4UserRunAction.hh>
#include <vector>

class SipmBarRunAction : public G4UserRunAction
{
public:
  explicit SipmBarRunAction(G4int sipmCount);
  ~SipmBarRunAction() override;

  void BeginOfRunAction(const G4Run* run) override;
  void EndOfRunAction(const G4Run* run) override;

  // All detected photon arrival times, one vector per SiPM (photonTimes_ns).
  std::vector<std::vector<double>>& AllPhotonTimeBuffers()
    { return fAllPhotonTimes; }

  // ---- First-N BY ARRIVAL (global): global / local / path --------------
  // First 5/10/15 photons to ARRIVE at each SiPM, for three pools
  // (any / direct / reflected). For each pool we store, for the SAME
  // photons in arrival order: global arrival times, local (flight) times,
  // and path lengths. Layout: [nIdx][sipm][values], nIdx 0->5 1->10 2->15.
  std::vector<std::vector<std::vector<double>>>& FirstNGlobalBuffers()          { return fFirstNGlobal; }
  std::vector<std::vector<std::vector<double>>>& FirstNLocalBuffers()           { return fFirstNLocal; }
  std::vector<std::vector<std::vector<double>>>& FirstNPathBuffers()            { return fFirstNPath; }
  std::vector<std::vector<std::vector<double>>>& FirstNDirectGlobalBuffers()    { return fFirstNDirectGlobal; }
  std::vector<std::vector<std::vector<double>>>& FirstNDirectLocalBuffers()     { return fFirstNDirectLocal; }
  std::vector<std::vector<std::vector<double>>>& FirstNDirectPathBuffers()      { return fFirstNDirectPath; }
  std::vector<std::vector<std::vector<double>>>& FirstNReflectedGlobalBuffers() { return fFirstNReflectedGlobal; }
  std::vector<std::vector<std::vector<double>>>& FirstNReflectedLocalBuffers()  { return fFirstNReflectedLocal; }
  std::vector<std::vector<std::vector<double>>>& FirstNReflectedPathBuffers()   { return fFirstNReflectedPath; }

private:
  G4int fSipmCount;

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