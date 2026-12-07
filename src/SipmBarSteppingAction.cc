#include "SipmBarSteppingAction.hh"
#include "SipmFilmBoundary.hh"

#include <G4LogicalBorderSurface.hh>
#include <G4OpticalSurface.hh>

#include <G4OpBoundaryProcess.hh>
#include <G4OpticalPhoton.hh>
#include <G4ProcessManager.hh>
#include <G4Step.hh>
#include <G4Track.hh>
#include <G4VProcess.hh>
#include <G4LogicalVolume.hh>
#include <G4VPhysicalVolume.hh>
#include <G4TouchableHistory.hh>
#include <G4ParticleDefinition.hh>
#include <G4AnalysisManager.hh>
#include <G4SystemOfUnits.hh>

G4ThreadLocal
std::unordered_map<G4int, G4int>* SipmBarSteppingAction::fReflCount = nullptr;

G4ThreadLocal
std::unordered_map<G4int, G4int>* SipmBarSteppingAction::fScatterCount = nullptr;

G4ThreadLocal
std::unordered_map<G4int, G4double>* SipmBarSteppingAction::fTileEntry = nullptr;

G4ThreadLocal std::unordered_map<G4int, std::pair<G4double, G4double>>*
SipmBarSteppingAction::fTrackOrigin = nullptr;

G4ThreadLocal G4int SipmBarSteppingAction::fProducedCount = 0;

namespace {
G4ThreadLocal G4OpBoundaryProcess* gBoundaryProc = nullptr;

// The optical boundary process of this thread (cached).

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

// Called every step: updates the counters above.
void SipmBarSteppingAction::UserSteppingAction(const G4Step* step)
{
  auto* track = step->GetTrack();

  // ---- Primary vertex this (non-optical) track descends from ------------
  if (track->GetCurrentStepNumber() == 1 &&
      track->GetDefinition() != G4OpticalPhoton::Definition()) {
    if (!fTrackOrigin)
      fTrackOrigin = new std::unordered_map<G4int, std::pair<G4double, G4double>>;

    const G4int tid = track->GetTrackID();
    if (track->GetParentID() == 0) {
      const auto v = track->GetVertexPosition();
      (*fTrackOrigin)[tid] = {v.x(), v.y()};
    } else {
      // Inherit from the parent; own vertex if the parent is unknown.
      auto it = fTrackOrigin->find(track->GetParentID());
      if (it != fTrackOrigin->end()) (*fTrackOrigin)[tid] = it->second;
      else {
        const auto v = track->GetVertexPosition();
        (*fTrackOrigin)[tid] = {v.x(), v.y()};
      }
    }
  }

  // ---- Time a charged primary enters a tile (photon-map t0) -------------
  if (track->GetParentID() == 0 &&
      track->GetDefinition()->GetPDGCharge() != 0.) {
    const auto* pre = step->GetPreStepPoint();
    if (pre->GetStepStatus() == fGeomBoundary) {
      const auto touch = pre->GetTouchableHandle();
      if (touch && touch->GetVolume()) {
        const G4String& lvName =
            touch->GetVolume()->GetLogicalVolume()->GetName();
        if (lvName.rfind("Scint", 0) == 0) {
          if (!fTileEntry)
            fTileEntry = new std::unordered_map<G4int, G4double>;
          const G4int copyNo = touch->GetCopyNumber();
          const G4double t   = pre->GetGlobalTime();
          auto it = fTileEntry->find(copyNo);
          if (it == fTileEntry->end() || t < it->second)
            (*fTileEntry)[copyNo] = t;
        }
      }
    }
  }

  if (track->GetDefinition() != G4OpticalPhoton::Definition()) return;

  // Count produced photons; re-emissions (OpWLS) are not new light.
  if (track->GetCurrentStepNumber() == 1) {
    const auto* creator = track->GetCreatorProcess();
    if (!creator || creator->GetProcessName() != "OpWLS") {
      ++fProducedCount;
      static G4ThreadLocal G4int hProduced = -1;
      auto* analysis = G4AnalysisManager::Instance();
      if (hProduced < 0) hProduced = analysis->GetH1Id("lambdaProduced");
      const G4double e_eV = track->GetKineticEnergy() / CLHEP::eV;
      if (e_eV > 0.) analysis->FillH1(hProduced, 1239.84 / e_eV);
    }
  }

  // A photon absorbed by OpWLS passes its origin on to its re-emissions.
  if (const auto* proc = step->GetPostStepPoint()->GetProcessDefinedStep()) {
    if (proc->GetProcessName() == "OpWLS") {
      if (!fTrackOrigin)
        fTrackOrigin = new std::unordered_map<G4int, std::pair<G4double, G4double>>;
      auto it = fTrackOrigin->find(track->GetParentID());
      if (it != fTrackOrigin->end()) {
        const auto origin = it->second;          // copy before inserting
        (*fTrackOrigin)[track->GetTrackID()] = origin;
      }
    }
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

  // Air-film boundary (near-contact wrap): status from SipmFilmBoundaryProcess.
  if (SipmFilmBoundaryProcess::LastWasFilm()) {
    if (SipmFilmBoundaryProcess::LastFilmReflected()) {
      if (!fReflCount) fReflCount = new std::unordered_map<G4int, G4int>;
      (*fReflCount)[track->GetTrackID()] += 1;
    }
    return;
  }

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
    case GroundVM2000GlueReflection:
    case CoatedDielectricReflection: {
      if (!fReflCount) fReflCount = new std::unordered_map<G4int, G4int>;
      (*fReflCount)[track->GetTrackID()] += 1;
      break;
    }
    case FresnelRefraction: {
      // On a back-painted surface (PTFE model) this is a reflection.
      const auto* prePV  = step->GetPreStepPoint()->GetPhysicalVolume();
      const auto* postPV = postPoint->GetPhysicalVolume();
      const auto* border = G4LogicalBorderSurface::GetSurface(prePV, postPV);
      const auto* surf = border ? dynamic_cast<const G4OpticalSurface*>(
                                      border->GetSurfaceProperty()) : nullptr;
      if (surf && (surf->GetFinish() == groundbackpainted ||
                   surf->GetFinish() == polishedbackpainted)) {
        if (!fReflCount) fReflCount = new std::unordered_map<G4int, G4int>;
        (*fReflCount)[track->GetTrackID()] += 1;
      }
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

G4double SipmBarSteppingAction::GetTileEntryTime(G4int tileCopyNo)
{
  if (!fTileEntry) return kNoEntryTime;
  auto it = fTileEntry->find(tileCopyNo);
  return (it == fTileEntry->end()) ? kNoEntryTime : it->second;
}

void SipmBarSteppingAction::GetTrackOrigin(G4int trackId,
                                           G4double& x, G4double& y)
{
  x = y = 1.e30;
  if (!fTrackOrigin) return;
  auto it = fTrackOrigin->find(trackId);
  if (it == fTrackOrigin->end()) return;
  x = it->second.first;
  y = it->second.second;
}

G4int SipmBarSteppingAction::GetProducedCount()
{
  return fProducedCount;
}

void SipmBarSteppingAction::ResetCounters()
{
  if (fReflCount)    fReflCount->clear();
  if (fScatterCount) fScatterCount->clear();
  if (fTileEntry)    fTileEntry->clear();
  if (fTrackOrigin)  fTrackOrigin->clear();
  fProducedCount = 0;
}