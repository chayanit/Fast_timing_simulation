#pragma once
// ---------------------------------------------------------------------------
// Thin air film between the tile and a near-contact side wrap: frustrated
// total internal reflection (light leaking through a sub-micron gap).
//
// Geant4's "coated" surface gives NaN polarisations in this geometry, so this
// process replaces the optical boundary process: at the film surfaces it uses
// the three-layer result (medium 1 | air film | medium 3) for the photon's
// s/p mix; everywhere else it calls Geant4 unchanged. Only installed when
// /sipm/det/sideContactGap > 0.
// ---------------------------------------------------------------------------
#include <G4OpBoundaryProcess.hh>
#include <G4VPhysicsConstructor.hh>

class G4OpticalSurface;

namespace SipmFilm
{
// Called by the detector construction (master, before the physics is built).
void     Configure(const G4OpticalSurface* filmSurface, G4double thickness,
                   G4double filmIndex);
G4bool   Enabled();      // film model active
G4double Thickness();    // film thickness
// Reflection probability for s and p light.
void     Reflectivity(G4double n1, G4double n3, G4double nFilm, G4double d,
                      G4double wavelength, G4double cos1,
                      G4double& Rs, G4double& Rp);
}  // namespace SipmFilm

class SipmFilmBoundaryProcess : public G4OpBoundaryProcess
{
 public:
  SipmFilmBoundaryProcess() : G4OpBoundaryProcess("OpBoundary") {}
  // Film surfaces: three-layer reflection/transmission; else Geant4.
  G4VParticleChange* PostStepDoIt(const G4Track& track,
                                  const G4Step& step) override;

  // What happened at the last boundary step of this thread: was it the film,
  // and was the photon reflected there? (The base class status is not
  // updated on film steps.)
  static G4bool LastWasFilm();
  static G4bool LastFilmReflected();
};

// Registered after G4OpticalPhysics: swaps the boundary process of the
// optical photon for SipmFilmBoundaryProcess when the film is enabled.
class SipmFilmPhysics : public G4VPhysicsConstructor
{
 public:
  SipmFilmPhysics() : G4VPhysicsConstructor("SipmFilmPhysics") {}
  void ConstructParticle() override {}
  void ConstructProcess() override;
};
