#pragma once

#include <G4String.hh>
#include <G4Types.hh>

class G4OpticalSurface;

// ============================================================================
//  Reflector surface models (wavelength- and angle-dependent).
//
//  Make() returns a new G4OpticalSurface for a G4LogicalBorderSurface; it
//  works whether the photon arrives from air or from the plastic.
//
//   Flat        specular, constant R
//   Lambertian  diffuse, constant R
//   Teflon      PTFE: specular Fresnel reflection at the surface (n ~ 1.35)
//               on top of a Lambertian volume reflector (IEEE TNS 55 (2008)
//               2432). R = hemispherical reflectance (integrating sphere).
//   ESR         3M ESR in air: plateau (>= 98 %) above a ~395 nm cut-off,
//               ~10 % below 370 nm; specular
//   Aluminium   complex refractive index (Appl. Opt. 34 (1995) 4755);
//               R from angle, polarisation and wavelength
// ============================================================================
namespace SipmReflectors
{
  enum class Type { Flat, Lambertian, Teflon, ESR, Aluminium };

  struct Params {
    G4double teflonIndex     = 1.35;   // refractive index of PTFE
    G4double teflonRoughness = 0.;     // sigma_alpha of the PTFE surface [rad]
    G4double esrPlateau      = 0.985;  // ESR reflectivity above the cut-off
    G4double esrCutoff       = 0.;     // ESR cut-off wavelength (G4 length)
    G4double esrLow          = 0.10;   // ESR reflectivity well below it
  };

  // New optical surface of this type with reflectance R.
  G4OpticalSurface* Make(Type type, const G4String& name, G4double R,
                         const Params& p);

  // Diffuse albedo that gives a total reflectance Rtotal (from air, 8 deg).
  G4double TeflonDiffuseAlbedo(G4double Rtotal, G4double nPTFE);

  // Unpolarised Fresnel reflectance n1 -> n2 at incidence angle theta.
  G4double Fresnel(G4double n1, G4double n2, G4double theta);

  // Reflectivity of ESR / aluminium at one wavelength (for printouts).
  G4double EsrReflectivity(G4double lambda, const Params& p);
  G4double AluminiumNormalR(G4double lambda, G4double nIncident = 1.);

  G4String Name(Type type);   // printable name of a model
}