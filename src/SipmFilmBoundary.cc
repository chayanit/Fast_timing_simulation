#include "SipmFilmBoundary.hh"

#include <G4GeometryTolerance.hh>
#include <G4LogicalBorderSurface.hh>
#include <G4Material.hh>
#include <G4MaterialPropertiesTable.hh>
#include <G4Navigator.hh>
#include <G4OpticalPhoton.hh>
#include <G4OpticalSurface.hh>
#include <G4PhysicalConstants.hh>
#include <G4ProcessManager.hh>
#include <G4ProcessVector.hh>
#include <G4Step.hh>
#include <G4SystemOfUnits.hh>
#include <G4Track.hh>
#include <G4TransportationManager.hh>
#include <G4VPhysicalVolume.hh>
#include <Randomize.hh>

#include <cmath>
#include <complex>

namespace
{
const G4OpticalSurface* gFilm      = nullptr;   // set once on the master
G4double                gThickness = 0.;
G4double                gIndex     = 1.000293;
G4ThreadLocal G4bool    tLastFilm      = false;
G4ThreadLocal G4bool    tLastReflected = false;

// Refractive index of a material at this energy (1 if none).
G4double RIndex(const G4Material* m, G4double energy)
{
  const auto* mpt = m ? m->GetMaterialPropertiesTable() : nullptr;
  const auto* v   = mpt ? mpt->GetProperty(kRINDEX) : nullptr;
  return v ? v->Value(energy) : 1.;
}

// A unit vector perpendicular to v.
G4ThreeVector AnyPerpendicular(const G4ThreeVector& v)
{
  G4ThreeVector p = v.orthogonal();
  return p.unit();
}
}  // namespace

namespace SipmFilm
{
void Configure(const G4OpticalSurface* s, G4double d, G4double nFilm)
{
  gFilm = s; gThickness = d; gIndex = nFilm;
}
G4bool   Enabled()   { return gFilm != nullptr && gThickness > 0.; }
G4double Thickness() { return gThickness; }

// Three layers: medium 1 (n1) | film (nf, thickness d) | medium 3 (n3).
// cos1 = cosine of the angle of incidence in medium 1. Complex cosines cover
// the evanescent cases; r = (r12 + r23 e^{2i beta}) / (1 + r12 r23 e^{2i beta}).
void Reflectivity(G4double n1, G4double n3, G4double nf, G4double d,
                  G4double wavelength, G4double cos1, G4double& Rs, G4double& Rp)
{
  using C = std::complex<G4double>;
  const G4double sin1 = std::sqrt(std::max(0., 1. - cos1 * cos1));
  const G4double kx   = n1 * sin1;                    // conserved n sin(theta)
  auto cosIn = [&](G4double n) {                      // Im >= 0: decays forward
    const C c2 = C(1. - (kx / n) * (kx / n), 0.);
    C c = std::sqrt(c2);
    if (c.imag() < 0.) c = -c;
    return c;
  };
  const C cf = cosIn(nf), c3 = cosIn(n3);
  if (c3.real() <= 0. && c3.imag() > 0.) { Rs = Rp = 1.; return; }  // no wave in medium 3
  const C c1(cos1, 0.);
  const C phase = std::exp(C(0., 2.) * (2. * CLHEP::pi / wavelength) * nf * d * cf);
  auto stack = [&](C r12, C r23) {
    const C r = (r12 + r23 * phase) / (1. + r12 * r23 * phase);
    return std::min(1., std::max(0., std::norm(r)));
  };
  // s (TE) and p (TM) Fresnel amplitudes
  const C rs12 = (n1 * c1 - nf * cf) / (n1 * c1 + nf * cf);
  const C rs23 = (nf * cf - n3 * c3) / (nf * cf + n3 * c3);
  const C rp12 = (nf * c1 - n1 * cf) / (nf * c1 + n1 * cf);
  const C rp23 = (n3 * cf - nf * c3) / (n3 * cf + nf * c3);
  Rs = stack(rs12, rs23);
  Rp = stack(rp12, rp23);
}
}  // namespace SipmFilm

G4bool SipmFilmBoundaryProcess::LastWasFilm()       { return tLastFilm; }
G4bool SipmFilmBoundaryProcess::LastFilmReflected() { return tLastReflected; }

G4VParticleChange* SipmFilmBoundaryProcess::PostStepDoIt(const G4Track& track,
                                                        const G4Step& step)
{
  tLastFilm = false;
  const G4StepPoint* pre  = step.GetPreStepPoint();
  const G4StepPoint* post = step.GetPostStepPoint();
  static const G4double tol =
      G4GeometryTolerance::GetInstance()->GetSurfaceTolerance();

  // Everything that is not a real step onto a film border: Geant4 as usual.
  if (!gFilm || post->GetStepStatus() != fGeomBoundary ||
      track.GetStepLength() <= tol)
    return G4OpBoundaryProcess::PostStepDoIt(track, step);
  const auto* ls = G4LogicalBorderSurface::GetSurface(pre->GetPhysicalVolume(),
                                                      post->GetPhysicalVolume());
  if (!ls || ls->GetSurfaceProperty() != gFilm)
    return G4OpBoundaryProcess::PostStepDoIt(track, step);

  // ---- the air film -------------------------------------------------------
  tLastFilm = true;
  aParticleChange.Initialize(track);
  aParticleChange.ProposeVelocity(track.GetVelocity());

  const auto* particle = track.GetDynamicParticle();
  const G4double energy = particle->GetTotalMomentum();
  const G4double lambda = CLHEP::h_Planck * CLHEP::c_light / energy;
  const G4ThreeVector p   = particle->GetMomentumDirection();
  G4ThreeVector       pol = particle->GetPolarization();

  G4bool valid = false;
  G4ThreeVector N = G4TransportationManager::GetTransportationManager()
                        ->GetNavigatorForTracking()
                        ->GetGlobalExitNormal(post->GetPosition(), &valid);
  if (!valid) {               // should not happen; leave it to Geant4
    tLastFilm = false;
    return G4OpBoundaryProcess::PostStepDoIt(track, step);
  }
  if (p * N > 0.) N = -N;     // N points back into medium 1
  const G4double cos1 = std::min(1., -(p * N));

  const G4double n1 = RIndex(pre->GetMaterial(), energy);
  const G4double n3 = RIndex(post->GetMaterial(), energy);
  G4double Rs = 1., Rp = 1.;
  SipmFilm::Reflectivity(n1, n3, gIndex, gThickness, lambda, cos1, Rs, Rp);

  // s/p share of THIS photon (plane of incidence = span(p, N))
  G4ThreeVector sHat = p.cross(N);
  sHat = (sHat.mag2() > 1e-24) ? sHat.unit() : AnyPerpendicular(p);
  if (pol.mag2() < 1e-24 || std::isnan(pol.mag2())) pol = AnyPerpendicular(p);
  const G4double as  = pol * sHat;                         // s amplitude
  const G4double fs  = std::min(1., as * as);
  const G4double R   = fs * Rs + (1. - fs) * Rp;
  const G4double sgn = (as < 0.) ? -1. : 1.;

  G4ThreeVector newP, newPol;
  if (G4UniformRand() < R) {                               // reflected
    tLastReflected = true;
    newP = (p - 2. * (p * N) * N).unit();
    const G4ThreeVector pHat = sHat.cross(newP).unit();
    newPol = sgn * std::sqrt(fs * Rs) * sHat
           + std::sqrt((1. - fs) * Rp) * pHat;
  } else {                                                 // through the film
    tLastReflected = false;
    const G4double eta  = n1 / n3;
    const G4double sin3 = eta * std::sqrt(std::max(0., 1. - cos1 * cos1));
    const G4double cos3 = std::sqrt(std::max(0., 1. - sin3 * sin3));
    newP = (eta * p + (eta * cos1 - cos3) * N).unit();     // Snell
    const G4double Ts = std::max(0., 1. - Rs), Tp = std::max(0., 1. - Rp);
    const G4ThreeVector pHat = sHat.cross(newP).unit();
    newPol = sgn * std::sqrt(fs * Ts) * sHat + std::sqrt((1. - fs) * Tp) * pHat;
    // speed in medium 3 (as Geant4 does after a refraction)
    const auto* mpt = post->GetMaterial()->GetMaterialPropertiesTable();
    const auto* gv  = mpt ? mpt->GetProperty(kGROUPVEL) : nullptr;
    if (gv) aParticleChange.ProposeVelocity(gv->Value(energy));
  }
  newPol = newPol - (newPol * newP) * newP;                // keep it transverse
  newPol = (newPol.mag2() > 1e-24) ? newPol.unit() : AnyPerpendicular(newP);

  aParticleChange.ProposeMomentumDirection(newP);
  aParticleChange.ProposePolarization(newPol);
  return &aParticleChange;
}

// Replaces the optical boundary process when the film model is enabled.
void SipmFilmPhysics::ConstructProcess()
{
  if (!SipmFilm::Enabled()) return;            // default runs: Geant4 untouched
  auto* pm = G4OpticalPhoton::Definition()->GetProcessManager();
  if (!pm) return;
  auto* list = pm->GetProcessList();
  for (G4int i = 0; i < (G4int)list->size(); ++i) {
    auto* old = dynamic_cast<G4OpBoundaryProcess*>((*list)[i]);
    if (!old || dynamic_cast<SipmFilmBoundaryProcess*>(old)) continue;
    pm->RemoveProcess(old);
    pm->AddDiscreteProcess(new SipmFilmBoundaryProcess());
    return;
  }
}
