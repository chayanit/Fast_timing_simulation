#pragma once

#include <G4Allocator.hh>
#include <G4THitsCollection.hh>
#include <G4VHit.hh>
#include <G4ThreeVector.hh>

// One track entering the scoring plane: ID, PDG code, charge, position
// and kinetic energy.
class SipmBarScoringPlaneHit : public G4VHit
{
public:
  SipmBarScoringPlaneHit();
  SipmBarScoringPlaneHit(G4int trackID, G4int pdg, G4double charge,
                          const G4ThreeVector& pos, G4double eKin);
  ~SipmBarScoringPlaneHit() override = default;
  SipmBarScoringPlaneHit(const SipmBarScoringPlaneHit& right) = default;
  SipmBarScoringPlaneHit& operator=(const SipmBarScoringPlaneHit& right) = default;

  G4int    GetTrackID() const { return fTrackID; }
  G4int    GetPDG()     const { return fPDG; }
  G4double GetCharge()  const { return fCharge; }
  G4double GetX()       const { return fPos.x(); }
  G4double GetY()       const { return fPos.y(); }
  G4double GetEKin()    const { return fEKin; }

  void Print() override;

  void* operator new(size_t);
  void  operator delete(void* hit);

private:
  G4int         fTrackID = -1;
  G4int         fPDG     = 0;
  G4double      fCharge  = 0.;
  G4ThreeVector fPos;
  G4double      fEKin    = 0.;
};

using SipmBarScoringPlaneHitsCollection = G4THitsCollection<SipmBarScoringPlaneHit>;

extern G4ThreadLocal G4Allocator<SipmBarScoringPlaneHit>* SipmBarScoringPlaneHitAllocator;