#include "SipmReflectors.hh"

#include <G4Exception.hh>
#include <G4MaterialPropertiesTable.hh>
#include <G4OpticalSurface.hh>
#include <G4PhysicalConstants.hh>
#include <G4SystemOfUnits.hh>

#include <algorithm>
#include <cmath>
#include <vector>

namespace
{
constexpr G4double kHc = 1239.84193;   // eV nm

// Photon-energy grid: 300-700 nm in 2 nm steps (same as the materials).
const std::vector<G4double>& Grid()
{
  static const std::vector<G4double> e = [] {
    std::vector<G4double> v;
    for (G4int i = 0; i <= 200; ++i) v.push_back(kHc / (700. - 2. * i) * eV);
    return v;
  }();
  return e;
}
// Wavelength in nm of a photon energy.
G4double LambdaNm(G4double e) { return kHc / (e / eV); }

// Evaporated aluminium (Appl. Opt. 34 (1995) 4755): lambda [nm], n, k.
struct NK { G4double nm, n, k; };
const NK kAl[] = {
  {248.0, 0.1814, 2.9029}, {310.0, 0.2800, 3.7081}, {326.3, 0.3147, 3.9165},
  {364.7, 0.3988, 4.3957}, {413.3, 0.5213, 5.0008}, {442.8, 0.6079, 5.3676},
  {476.9, 0.7278, 5.7781}, {516.6, 0.8734, 6.2418}, {563.6, 1.0728, 6.7839},
  {619.9, 1.3660, 7.4052}, {652.2, 1.5724, 7.7354}, {688.8, 1.8301, 8.0601},
  {729.3, 2.1606, 8.3565}, {774.9, 2.6154, 8.4914}};

// Interpolated n and k of aluminium.
void AlNK(G4double nm, G4double& n, G4double& k)
{
  const G4int N = sizeof(kAl) / sizeof(kAl[0]);
  if (nm <= kAl[0].nm)     { n = kAl[0].n;     k = kAl[0].k;     return; }
  if (nm >= kAl[N - 1].nm) { n = kAl[N - 1].n; k = kAl[N - 1].k; return; }
  for (G4int i = 0; i + 1 < N; ++i)
    if (nm <= kAl[i + 1].nm) {
      const G4double t = (nm - kAl[i].nm) / (kAl[i + 1].nm - kAl[i].nm);
      n = kAl[i].n + t * (kAl[i + 1].n - kAl[i].n);
      k = kAl[i].k + t * (kAl[i + 1].k - kAl[i].k);
      return;
    }
}

// Surface table with EFFICIENCY = 0 (reflectors never detect).
G4MaterialPropertiesTable* BaseTable()
{
  const auto& E = Grid();
  auto* t = new G4MaterialPropertiesTable();
  t->AddProperty("EFFICIENCY", E, std::vector<G4double>(E.size(), 0.));
  return t;
}

// Adds a wavelength-independent property.
void AddConst(G4MaterialPropertiesTable* t, const char* key, G4double v)
{
  const auto& E = Grid();
  t->AddProperty(key, E, std::vector<G4double>(E.size(), v));
}

// Fatal error unless 0 <= R <= 1.
void CheckR(G4double R, const G4String& name)
{
  if (R < 0. || R > 1.) {
    G4ExceptionDescription ed;
    ed << "Reflectivity " << R << " for " << name << " is outside [0, 1].";
    G4Exception("SipmReflectors::Make", "Refl01", FatalException, ed);
  }
}
}  // namespace

namespace SipmReflectors
{
G4double Fresnel(G4double n1, G4double n2, G4double theta)
{
  const G4double s1 = std::sin(theta), c1 = std::cos(theta);
  const G4double s2 = n1 / n2 * s1;
  if (s2 >= 1.) return 1.;
  const G4double c2 = std::sqrt(1. - s2 * s2);
  const G4double rs = (n1 * c1 - n2 * c2) / (n1 * c1 + n2 * c2);
  const G4double rp = (n2 * c1 - n1 * c2) / (n2 * c1 + n1 * c2);
  return 0.5 * (rs * rs + rp * rp);
}

G4double TeflonDiffuseAlbedo(G4double Rtotal, G4double nPTFE)
{
  // Diffuse light inside the PTFE surface layer escaping to air: Lambertian
  // flux, cos-weighted, through the n -> 1 interface (TIR above the
  // critical angle sends it back to the volume reflector).
  const G4int N = 4000;
  G4double Td = 0.;
  for (G4int i = 0; i < N; ++i) {
    const G4double th = (i + 0.5) * halfpi / N;
    Td += (1. - Fresnel(nPTFE, 1., th)) * 2. * std::sin(th) * std::cos(th)
        * (halfpi / N);
  }
  // Rtotal = F + (1-F) * A,  A = Rd*Td / (1 - Rd*(1-Td))   (8 deg, from air)
  const G4double F = Fresnel(1., nPTFE, 8. * deg);
  const G4double A = (Rtotal - F) / (1. - F);
  if (A <= 0.) return 0.;
  const G4double Rd = A / (Td + A * (1. - Td));
  return std::min(1., Rd);
}

G4double EsrReflectivity(G4double lambda, const Params& p)
{
  // Logistic edge, 3 nm wide: ~0.12 at 385 nm, 0.5 of the step at the
  // cut-off, within 1 % of the plateau 15 nm above it. Cut-off 395 nm and
  // the edge position: Janecek, IEEE TNS 59 (2012) 490; ~90 % absorbed below
  // 370 nm: arXiv:1706.03687. The 3 nm width is assumed.
  const G4double w = 3. * nm;
  return p.esrLow + (p.esrPlateau - p.esrLow)
                  / (1. + std::exp(-(lambda - p.esrCutoff) / w));
}

G4double AluminiumNormalR(G4double lambda, G4double nIncident)
{
  G4double n, k;
  AlNK(lambda / nm, n, k);
  const G4double a = n - nIncident, b = n + nIncident;
  return (a * a + k * k) / (b * b + k * k);
}

G4String Name(Type type)
{
  switch (type) {
    case Type::Flat:       return "flat specular";
    case Type::Lambertian: return "Lambertian";
    case Type::Teflon:     return "PTFE (Fresnel + Lambertian)";
    case Type::ESR:        return "ESR (R(lambda), specular)";
    case Type::Aluminium:  return "aluminium (complex n, angle + lambda)";
  }
  return "?";
}

G4OpticalSurface* Make(Type type, const G4String& name, G4double R,
                       const Params& p)
{
  const auto& E = Grid();
  auto* s = new G4OpticalSurface(name);
  s->SetModel(unified);
  auto* t = BaseTable();

  switch (type) {
    case Type::Flat:
      CheckR(R, name);
      s->SetType(dielectric_metal);
      s->SetFinish(polished);
      AddConst(t, "REFLECTIVITY", R);
      break;

    case Type::Lambertian:
      CheckR(R, name);
      s->SetType(dielectric_metal);
      s->SetFinish(groundfrontpainted);
      AddConst(t, "REFLECTIVITY", R);
      break;

    case Type::Teflon: {
      // Thin PTFE surface layer (RINDEX in the surface table) with a
      // diffuse reflector behind it ("back-painted"): Fresnel reflection or
      // refraction at the PTFE surface for every photon, microfacets of
      // width teflonRoughness; refracted photons are reflected
      // Lambertian with the diffuse albedo (or absorbed) and must refract
      // out again (TIR inside sends them back to the reflector).
      // SPECULARLOBECONSTANT 1: the Fresnel reflection is specular about the
      // facet (without it the unified model would make it Lambertian).
      CheckR(R, name);
      s->SetType(dielectric_dielectric);
      s->SetFinish(groundbackpainted);
      s->SetSigmaAlpha(p.teflonRoughness);
      AddConst(t, "RINDEX", p.teflonIndex);
      AddConst(t, "REFLECTIVITY", TeflonDiffuseAlbedo(R, p.teflonIndex));
      AddConst(t, "SPECULARLOBECONSTANT", 1.);
      AddConst(t, "SPECULARSPIKECONSTANT", 0.);
      AddConst(t, "BACKSCATTERCONSTANT", 0.);
      break;
    }

    case Type::ESR: {
      s->SetType(dielectric_metal);
      s->SetFinish(polished);
      std::vector<G4double> r;
      for (G4double e : E) r.push_back(EsrReflectivity(LambdaNm(e) * nm, p));
      t->AddProperty("REFLECTIVITY", E, r);
      break;
    }

    case Type::Aluminium: {
      // No REFLECTIVITY entry: Geant4 then computes it from the complex
      // index for each photon (REFLECTIVITY would take precedence).
      s->SetType(dielectric_metal);
      s->SetFinish(polished);
      std::vector<G4double> nr, ni;
      for (G4double e : E) {
        G4double n, k;
        AlNK(LambdaNm(e), n, k);
        nr.push_back(n);
        ni.push_back(k);
      }
      t->AddProperty("REALRINDEX", E, nr);
      t->AddProperty("IMAGINARYRINDEX", E, ni);
      break;
    }
  }
  s->SetMaterialPropertiesTable(t);
  return s;
}
}  // namespace SipmReflectors