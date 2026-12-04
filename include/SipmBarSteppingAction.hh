#pragma once
#include <G4Types.hh>
#include <G4Threading.hh>
#include <G4UserSteppingAction.hh>
#include <unordered_map>
#include <utility>

// Per-event bookkeeping of optical photons (reflections, scatters, number
// produced) and of the primaries (tile entry time, impact point of origin).
class SipmBarSteppingAction : public G4UserSteppingAction
{
 public:
  SipmBarSteppingAction()  = default;
  ~SipmBarSteppingAction() override = default;

  void UserSteppingAction(const G4Step* step) override;

  // Reflections / Rayleigh scatters of an optical photon so far.
  static G4int GetReflectionCount(G4int trackId);
  static G4int GetScatterCount(G4int trackId);
  // Optical photons produced this event (re-emissions not counted).
  static G4int GetProducedCount();

  // Time a primary charged track first entered this tile (t = 0 of the
  // photon-map time window), or kNoEntryTime.
  static constexpr G4double kNoEntryTime = 1.e30;
  static G4double GetTileEntryTime(G4int tileCopyNo);

  // (x, y) of the primary vertex this track descends from. For an optical
  // photon, look up its ParentID (photons themselves are not stored).
  static void GetTrackOrigin(G4int trackId, G4double& x, G4double& y);

  // Clears all counters (start of each event).
  static void ResetCounters();

 private:
  static G4ThreadLocal std::unordered_map<G4int, G4int>* fReflCount;
  static G4ThreadLocal std::unordered_map<G4int, G4int>* fScatterCount;
  static G4ThreadLocal std::unordered_map<G4int, G4double>* fTileEntry;
  static G4ThreadLocal std::unordered_map<G4int, std::pair<G4double, G4double>>* fTrackOrigin;
  static G4ThreadLocal G4int fProducedCount;
};
