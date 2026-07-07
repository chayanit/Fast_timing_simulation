#include "SipmBarSteppingAction.hh"

#include <G4OpBoundaryProcess.hh>
#include <G4OpticalPhoton.hh>
#include <G4ProcessManager.hh>
#include <G4Step.hh>
#include <G4Track.hh>
#include <G4VProcess.hh>

G4ThreadLocal
std::unordered_map<G4int, G4int>* SipmBarSteppingAction::fReflCount = nullptr;

G4ThreadLocal
std::unordered_map<G4int, G4int>* SipmBarSteppingAction::fScatterCount = nullptr;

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
}

void SipmBarSteppingAction::UserSteppingAction(const G4Step* step)
{
  auto* track = step->GetTrack();

  if (track->GetDefinition() != G4OpticalPhoton::Definition()) return;

  if (track->GetCurrentStepNumber() == 1) {
    ++fProducedCount;
  }

  if (auto* proc = step->GetPostStepPoint()->GetProcessDefinedStep()) {
    if (proc->GetProcessName() == "OpRayleigh") {
      if (!fScatterCount) fScatterCount = new std::unordered_map<G4int, G4int>;
      (*fScatterCount)[track->GetTrackID()] += 1;
    }
  }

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

G4int SipmBarSteppingAction::GetScatterCount(G4int trackId)
{
  if (!fScatterCount) return 0;
  auto it = fScatterCount->find(trackId);
  return (it == fScatterCount->end()) ? 0 : it->second;
}

G4int SipmBarSteppingAction::GetProducedCount()
{
  return fProducedCount;
}

void SipmBarSteppingAction::ResetCounters()
{
  if (fReflCount)    fReflCount->clear();
  if (fScatterCount) fScatterCount->clear();
  fProducedCount = 0;
}