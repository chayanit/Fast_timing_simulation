#include "SipmBarSteppingAction.hh"

#include <G4OpBoundaryProcess.hh>
#include <G4OpticalPhoton.hh>
#include <G4ProcessManager.hh>
#include <G4Step.hh>
#include <G4Track.hh>

G4ThreadLocal
std::unordered_map<G4int, G4int>* SipmBarSteppingAction::fReflCount = nullptr;

// Per-event count of optical photons PRODUCED on this thread (counted once
// at each photon's first step). Reset by ResetCounters() each event.
G4ThreadLocal G4int SipmBarSteppingAction::fProducedCount = 0;

namespace {
G4ThreadLocal G4OpBoundaryProcess* gBoundaryProc = nullptr;

G4OpBoundaryProcess* FindBoundaryProcess()
{
  if (gBoundaryProc) return gBoundaryProc;

  auto* pm = G4OpticalPhoton::Definition()->GetProcessManager();
  if (!pm) return nullptr;

  auto* pvec = pm->GetProcessList();
  for (G4int i = 0; i < (G4int)pvec->size(); ++i) {
    if (auto* bp = dynamic_cast<G4OpBoundaryProcess*>((*pvec)[i])) {
      gBoundaryProc = bp;
      return bp;
    }
  }
  return nullptr;
}
}  // namespace

void SipmBarSteppingAction::UserSteppingAction(const G4Step* step)
{
  auto* track = step->GetTrack();

  // Only care about optical photons
  if (track->GetDefinition() != G4OpticalPhoton::Definition()) return;

  // Count each optical photon once, at its first step (i.e. at production).
  // This is the number of optical photons created in the event = in this
  // grid region. NOTE: includes both Scintillation and Cherenkov photons.
  // To count scintillation only, gate on the creator process, e.g.:
  //   const auto* cp = track->GetCreatorProcess();
  //   if (cp && cp->GetProcessName() == "Scintillation") ++fProducedCount;
  if (track->GetCurrentStepNumber() == 1) {
    ++fProducedCount;
  }

  // Only care about boundary steps for reflection counting
  auto* postPoint = step->GetPostStepPoint();
  if (postPoint->GetStepStatus() != fGeomBoundary) return;

  auto* boundary = FindBoundaryProcess();
  if (!boundary) return;

  const auto status = boundary->GetStatus();

  switch (status) {
    case FresnelReflection:
    case TotalInternalReflection:
    case LambertianReflection:
    case LobeReflection:
    case SpikeReflection:
    case BackScattering:
    case PolishedLumirrorAirReflection:
    case PolishedLumirrorGlueReflection:
    case PolishedAirReflection:
    case PolishedTeflonAirReflection:
    case PolishedTiOAirReflection:
    case PolishedTyvekAirReflection:
    case PolishedVM2000AirReflection:
    case PolishedVM2000GlueReflection:
    case EtchedLumirrorAirReflection:
    case EtchedLumirrorGlueReflection:
    case EtchedAirReflection:
    case EtchedTeflonAirReflection:
    case EtchedTiOAirReflection:
    case EtchedTyvekAirReflection:
    case EtchedVM2000AirReflection:
    case EtchedVM2000GlueReflection:
    case GroundLumirrorAirReflection:
    case GroundLumirrorGlueReflection:
    case GroundAirReflection:
    case GroundTeflonAirReflection:
    case GroundTiOAirReflection:
    case GroundTyvekAirReflection:
    case GroundVM2000AirReflection:
    case GroundVM2000GlueReflection: {
      if (!fReflCount) fReflCount = new std::unordered_map<G4int, G4int>;
      (*fReflCount)[track->GetTrackID()] += 1;
      break;
    }
    default:
      break;
  }
}

G4int SipmBarSteppingAction::GetReflectionCount(G4int trackId)
{
  if (!fReflCount) return 0;
  auto it = fReflCount->find(trackId);
  return (it == fReflCount->end()) ? 0 : it->second;
}

G4int SipmBarSteppingAction::GetProducedCount()
{
  return fProducedCount;
}

void SipmBarSteppingAction::ResetCounters()
{
  if (fReflCount) fReflCount->clear();
  fProducedCount = 0;
}