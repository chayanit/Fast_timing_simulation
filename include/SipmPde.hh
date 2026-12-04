#pragma once

#include <G4String.hh>
#include <G4Types.hh>

// ============================================================================
//  SiPM photon detection efficiency vs wavelength (set before
//  /run/initialize on the master, read-only afterwards).
//
//  Models
//    S14160-3050HS (default): Hamamatsu datasheet curve at 2.7 V overvoltage
//    generic : hand-made table, peak 0.40 at 420 nm (not a real sensor)
//    file    : two columns "wavelength_nm PDE" (fraction or %), '#' comments
//
//  Window correction (default on): the datasheet PDE includes the air ->
//  window Fresnel loss, which Geant4 simulates itself, so the curve is
//  divided by (1 - R_air-window).
//  Overvoltage: scales the curve with the datasheet PDE(450 nm) vs
//  overvoltage (1.69-3.21 V), relative to 2.7 V.
// ============================================================================
namespace SipmPde
{
  void     SetModel(const G4String& name);   // "S14160-3050HS", "generic", "file"
  void     LoadFile(const G4String& path);           // reads a curve, selects "file"
  void     SetWindowCorrection(G4bool on, G4double windowIndex);
  void     SetOvervoltage(G4double volts);           // S14160 PDE(OV)
  G4double OvervoltageScale();                       // PDE(OV) / PDE(2.7 V)

  G4double Value(G4double wavelength_nm);            // PDE used in the simulation
  G4double DatasheetValue(G4double wavelength_nm);   // curve without corrections
  G4double WindowFactor();                           // 1 / (1 - R_air-window)
  G4String Describe();                               // one-line summary
}