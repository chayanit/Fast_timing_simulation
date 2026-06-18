#pragma once

#include <G4Types.hh>           // G4int
#include <G4Threading.hh>       // G4ThreadLocal
#include <G4UserSteppingAction.hh>
#include <unordered_map>

// Counts the number of optical-boundary reflections each optical photon
// undergoes during its lifetime. The count is stored per-track-ID, then
// looked up by the sensitive detector when the photon is finally
// absorbed in a SiPM.
//
// "Reflection" = the photon hit an optical boundary AND did NOT cross it
// (StepStatus == fGeomBoundary, but the photon stays alive in the same
//  material on the other side).
//
// This is much more accurate than the GetCurrentStepNumber() heuristic
// in SipmBarSiPMSD because it ignores transmission boundaries.
class SipmBarSteppingAction : public G4UserSteppingAction
{
 public:
  SipmBarSteppingAction()  = default;
  ~SipmBarSteppingAction() override = default;

  void UserSteppingAction(const G4Step* step) override;

  // Public accessor — the SD calls this with the photon's track ID
  static G4int GetReflectionCount(G4int trackId);
  static G4int GetProducedCount();

  // Called at end-of-event to clear the per-track map (per thread)
  static void ResetCounters();

 private:
  // thread-local map from track ID → reflection count
  static G4ThreadLocal std::unordered_map<G4int, G4int>* fReflCount;
  static G4ThreadLocal G4int fProducedCount;
};