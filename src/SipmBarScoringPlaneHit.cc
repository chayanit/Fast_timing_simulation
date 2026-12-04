#include "SipmBarScoringPlaneHit.hh"

#include <G4SystemOfUnits.hh>

G4ThreadLocal G4Allocator<SipmBarScoringPlaneHit>* SipmBarScoringPlaneHitAllocator = nullptr;

SipmBarScoringPlaneHit::SipmBarScoringPlaneHit()
  : G4VHit()
{}

SipmBarScoringPlaneHit::SipmBarScoringPlaneHit(G4int trackID, G4int pdg, G4double charge,
                                                const G4ThreeVector& pos, G4double eKin)
  : fTrackID(trackID), fPDG(pdg), fCharge(charge), fPos(pos), fEKin(eKin)
{}

void SipmBarScoringPlaneHit::Print()
{
  G4cout << "SipmBarScoringPlaneHit: track " << fTrackID << "  PDG " << fPDG
         << "  q " << fCharge << "  pos (" << fPos.x()/CLHEP::mm << ", "
         << fPos.y()/CLHEP::mm << ") mm  Ekin " << fEKin/CLHEP::MeV << " MeV"
         << G4endl;
}

void* SipmBarScoringPlaneHit::operator new(size_t)
{
  if (!SipmBarScoringPlaneHitAllocator)
    SipmBarScoringPlaneHitAllocator = new G4Allocator<SipmBarScoringPlaneHit>;
  return SipmBarScoringPlaneHitAllocator->MallocSingle();
}

void SipmBarScoringPlaneHit::operator delete(void* hit)
{
  SipmBarScoringPlaneHitAllocator->FreeSingle(static_cast<SipmBarScoringPlaneHit*>(hit));
}