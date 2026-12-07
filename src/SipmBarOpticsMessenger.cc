#include "SipmBarOpticsMessenger.hh"
#include "SipmBarDetectorConstruction.hh"
#include "SipmPde.hh"

#include <G4SystemOfUnits.hh>
#include <G4UIcmdWithABool.hh>
#include <G4UIcmdWithADouble.hh>
#include <G4UIcmdWithADoubleAndUnit.hh>
#include <G4UIcmdWithAString.hh>
#include <G4UIdirectory.hh>
#include <G4UIcommand.hh>
#include <G4UIparameter.hh>

#include <array>
#include <sstream>

void SipmBarOpticsMessenger::MakePerScint(PerScint& c, const G4String& tag,
                                          const G4String& label)
{
  const G4String d = "/sipm/optics/" + tag + "/";
  c.dir = new G4UIdirectory(d.c_str());
  c.dir->SetGuidance((label + " scintillation parameters (PreInit).").c_str());

  c.yield = new G4UIcmdWithADouble((d + "yield").c_str(), this);
  c.yield->SetGuidance("Scintillation yield in photons per MeV (Eljen: "
                       "10000 EJ-200, 10400 EJ-204, for 1 MeV electrons).");
  c.yield->SetParameterName("Y", false);
  c.yield->SetRange("Y>0.");
  c.yield->AvailableForStates(G4State_PreInit);

  c.riseTime = new G4UIcmdWithADoubleAndUnit((d + "riseTime").c_str(), this);
  c.riseTime->SetGuidance("Rise time tau_r of the bi-exponential "
                          "(exp(-t/td)-exp(-t/tr))/(td-tr). Converted to "
                          "Geant4's SCINTILLATIONRISETIME = tr*td/(td-tr). "
                          "0 = no rise.");
  c.riseTime->SetParameterName("tr", false);
  c.riseTime->SetDefaultUnit("ns");
  c.riseTime->SetRange("tr>=0.");
  c.riseTime->AvailableForStates(G4State_PreInit);

  c.decayTime = new G4UIcmdWithADoubleAndUnit((d + "decayTime").c_str(), this);
  c.decayTime->SetGuidance("Decay time tau_d of the scintillation and of the "
                           "re-emission (self-absorption).");
  c.decayTime->SetParameterName("td", false);
  c.decayTime->SetDefaultUnit("ns");
  c.decayTime->SetRange("td>0.");
  c.decayTime->AvailableForStates(G4State_PreInit);

  c.birks = new G4UIcmdWithADouble((d + "birks").c_str(), this);
  c.birks->SetGuidance("Birks constant kB in mm/MeV (0 = no quenching).");
  c.birks->SetParameterName("kB", false);
  c.birks->SetRange("kB>=0.");
  c.birks->AvailableForStates(G4State_PreInit);

  c.absLength = new G4UIcmdWithADoubleAndUnit((d + "absLength").c_str(), this);
  c.absLength->SetGuidance("Bulk light attenuation length (datasheet: 380 cm "
                           "EJ-200, 160 cm EJ-204).");
  c.absLength->SetParameterName("L", false);
  c.absLength->SetDefaultUnit("cm");
  c.absLength->SetRange("L>0.");
  c.absLength->AvailableForStates(G4State_PreInit);
}

SipmBarOpticsMessenger::SipmBarOpticsMessenger(SipmBarDetectorConstruction* det)
  : G4UImessenger(), fDetector(det)
{
  fDir = new G4UIdirectory("/sipm/optics/");
  fDir->SetGuidance("Scintillator optics and optical physics (PreInit).");

  MakePerScint(fEJ200, "ej200", "EJ-200");
  MakePerScint(fEJ204, "ej204", "EJ-204");

  fDispersionCmd = new G4UIcmdWithABool("/sipm/optics/dispersion", this);
  fDispersionCmd->SetGuidance("true: measured n(lambda) of BC-408/BC-404 "
                              "(arXiv:2608.13710). false: flat n = 1.58.");
  fDispersionCmd->SetParameterName("on", false);
  fDispersionCmd->AvailableForStates(G4State_PreInit);

  fSelfAbsCmd = new G4UIcmdWithABool("/sipm/optics/selfAbsorption", this);
  fSelfAbsCmd->SetGuidance("Absorption of the blue emission tail by the "
                           "fluor and re-emission (G4OpWLS).");
  fSelfAbsCmd->SetParameterName("on", false);
  fSelfAbsCmd->AvailableForStates(G4State_PreInit);

  fBirksEnableCmd = new G4UIcmdWithABool("/sipm/optics/birksEnable", this);
  fBirksEnableCmd->SetGuidance("Birks quenching on (default) or off for both "
                               "plastics. Off keeps the kB values unused.");
  fBirksEnableCmd->SetParameterName("on", false);
  fBirksEnableCmd->AvailableForStates(G4State_PreInit);

  fDecayEnableCmd = new G4UIcmdWithABool("/sipm/optics/decayEnable", this);
  fDecayEnableCmd->SetGuidance("Scintillation emission time on (default) or "
                               "off. Off: photons are emitted at the time of "
                               "the energy deposit (no decay, no rise, no "
                               "re-emission delay).");
  fDecayEnableCmd->SetParameterName("on", false);
  fDecayEnableCmd->AvailableForStates(G4State_PreInit);

  fEmissionModelCmd =
      new G4UIcmdWithAString("/sipm/optics/emissionModel", this);
  fEmissionModelCmd->SetGuidance("Scintillation emission time. biexp: Geant4 "
                                 "rise/decay (ej20x/riseTime, decayTime). "
                                 "cascade4: no delay in Geant4; the SiPM adds "
                                 "the sum of four exponentials (cascadeTau) "
                                 "to every detected photon except Cherenkov. "
                                 "Needs decayEnable true.");
  fEmissionModelCmd->SetParameterName("model", false);
  fEmissionModelCmd->SetCandidates("biexp cascade4");
  fEmissionModelCmd->AvailableForStates(G4State_PreInit);

  fCascadeTauCmd = new G4UIcommand("/sipm/optics/cascadeTau", this);
  fCascadeTauCmd->SetGuidance("Time constants of the 4-step cascade: matrix, "
                              "transfer 1, transfer 2, emission, then a unit. "
                              "Default (EJ-204, Gorbounov Note 1): "
                              "10 339 823 797 ps. 0 skips a step.");
  for (const char* name : {"tau1", "tau2", "tau3", "tau4"}) {
    auto* p = new G4UIparameter(name, 'd', false);
    p->SetParameterRange((G4String(name) + ">=0.").c_str());
    fCascadeTauCmd->SetParameter(p);
  }
  auto* unit = new G4UIparameter("unit", 's', true);
  unit->SetDefaultValue("ps");
  unit->SetParameterCandidates("ps ns");
  fCascadeTauCmd->SetParameter(unit);
  fCascadeTauCmd->AvailableForStates(G4State_PreInit);

  fSptrSigmaCmd = new G4UIcmdWithADoubleAndUnit("/sipm/optics/sptrSigma", this);
  fSptrSigmaCmd->SetGuidance("Gaussian single-photon time resolution (sigma, "
                             "not FWHM) added to every detected photon. "
                             "0 = off (default).");
  fSptrSigmaCmd->SetParameterName("sigma", false);
  fSptrSigmaCmd->SetRange("sigma>=0.");
  fSptrSigmaCmd->SetDefaultUnit("ps");
  fSptrSigmaCmd->AvailableForStates(G4State_PreInit);

  fWlsQYCmd = new G4UIcmdWithADouble("/sipm/optics/wlsQuantumYield", this);
  fWlsQYCmd->SetGuidance("Mean number of re-emitted photons per absorbed one.");
  fWlsQYCmd->SetParameterName("q", false);
  fWlsQYCmd->SetRange("q>=0. && q<=1.");
  fWlsQYCmd->AvailableForStates(G4State_PreInit);

  fWlsEdgeCmd = new G4UIcmdWithADoubleAndUnit("/sipm/optics/wlsEdgeWidth", this);
  fWlsEdgeCmd->SetGuidance("e-folding width of the self-absorption edge above "
                           "372 nm (assumed; the 372 nm length is measured).");
  fWlsEdgeCmd->SetParameterName("w", false);
  fWlsEdgeCmd->SetDefaultUnit("nm");
  fWlsEdgeCmd->SetRange("w>0.");
  fWlsEdgeCmd->AvailableForStates(G4State_PreInit);

  fRoughnessCmd = new G4UIcmdWithADoubleAndUnit("/sipm/optics/faceRoughness", this);
  fRoughnessCmd->SetGuidance("sigma_alpha of the tile faces that touch air "
                             "(3.45 deg = diamond-polished EJ-200, "
                             "arXiv:2407.10741). 0 = perfectly smooth.");
  fRoughnessCmd->SetParameterName("a", false);
  fRoughnessCmd->SetDefaultUnit("deg");
  fRoughnessCmd->SetRange("a>=0.");
  fRoughnessCmd->AvailableForStates(G4State_PreInit);

  fPdeScaleCmd = new G4UIcmdWithADouble("/sipm/optics/pdeScale", this);
  fPdeScaleCmd->SetGuidance("Extra factor on the SiPM PDE curve (on top of "
                            "sipmOvervoltage). Tune to the measured p.e. yield.");
  fPdeScaleCmd->SetParameterName("s", false);
  fPdeScaleCmd->SetRange("s>0.");
  fPdeScaleCmd->AvailableForStates(G4State_PreInit);

  fGlueIndexCmd = new G4UIcmdWithADouble("/sipm/optics/glueIndex", this);
  fGlueIndexCmd->SetGuidance("Refractive index of the socket glue (EJ-500: 1.57).");
  fGlueIndexCmd->SetParameterName("n", false);
  fGlueIndexCmd->SetRange("n>=1.");
  fGlueIndexCmd->AvailableForStates(G4State_PreInit);

  fWindowIndexCmd = new G4UIcmdWithADouble("/sipm/optics/sipmWindowIndex", this);
  fWindowIndexCmd->SetGuidance("Refractive index of the SiPM window (HPK: "
                               "silicone 1.57, epoxy 1.55).");
  fWindowIndexCmd->SetParameterName("n", false);
  fWindowIndexCmd->SetRange("n>=1.");
  fWindowIndexCmd->AvailableForStates(G4State_PreInit);

  fFaceGapCmd = new G4UIcmdWithADoubleAndUnit("/sipm/det/faceGap", this);
  fFaceGapCmd->SetGuidance("Air gap between the tile faces and the top/bottom "
                           "mirrors. 0 (default) = mirror in contact, no total "
                           "internal reflection at the faces.");
  fFaceGapCmd->SetParameterName("g", false);
  fFaceGapCmd->SetDefaultUnit("um");
  fFaceGapCmd->SetRange("g>=0.");
  fFaceGapCmd->AvailableForStates(G4State_PreInit);

  fFaceReflCmd = new G4UIcmdWithAString("/sipm/det/faceReflector", this);
  fFaceReflCmd->SetGuidance("Top/bottom reflector model: flat (specular, "
                            "constant faceReflectivity; default), esr "
                            "(3M ESR, R(lambda) with 395 nm cut-off), "
                            "aluminium (complex index: R(angle, lambda)), "
                            "teflon (PTFE model, R = faceReflectivity).");
  fFaceReflCmd->SetParameterName("model", false);
  fFaceReflCmd->SetCandidates("flat esr aluminium aluminum teflon");
  fFaceReflCmd->AvailableForStates(G4State_PreInit);

  fTeflonModelCmd = new G4UIcmdWithAString("/sipm/optics/teflonModel", this);
  fTeflonModelCmd->SetGuidance("fresnel (default): specular Fresnel reflection "
                               "at the PTFE surface (~2 % at normal incidence, "
                               "~30 % at grazing) + Lambertian volume "
                               "reflection. lambertian: purely diffuse (old).");
  fTeflonModelCmd->SetParameterName("model", false);
  fTeflonModelCmd->SetCandidates("fresnel lambertian");
  fTeflonModelCmd->AvailableForStates(G4State_PreInit);

  fTeflonIndexCmd = new G4UIcmdWithADouble("/sipm/optics/teflonIndex", this);
  fTeflonIndexCmd->SetGuidance("Refractive index of PTFE (1.35-1.38 visible).");
  fTeflonIndexCmd->SetParameterName("n", false);
  fTeflonIndexCmd->SetRange("n>1.");
  fTeflonIndexCmd->AvailableForStates(G4State_PreInit);

  fTeflonRoughCmd = new G4UIcmdWithADoubleAndUnit("/sipm/optics/teflonRoughness", this);
  fTeflonRoughCmd->SetGuidance("sigma_alpha of the PTFE surface facets "
                               "(width of the specular lobe; assumed 10 deg).");
  fTeflonRoughCmd->SetParameterName("a", false);
  fTeflonRoughCmd->SetDefaultUnit("deg");
  fTeflonRoughCmd->SetRange("a>=0.");
  fTeflonRoughCmd->AvailableForStates(G4State_PreInit);

  fEsrReflCmd = new G4UIcmdWithADouble("/sipm/optics/esrReflectivity", this);
  fEsrReflCmd->SetGuidance("ESR reflectivity above the cut-off (3M: >= 0.98).");
  fEsrReflCmd->SetParameterName("R", false);
  fEsrReflCmd->SetRange("R>=0. && R<=1.");
  fEsrReflCmd->AvailableForStates(G4State_PreInit);

  fEsrCutoffCmd = new G4UIcmdWithADoubleAndUnit("/sipm/optics/esrCutoff", this);
  fEsrCutoffCmd->SetGuidance("ESR cut-off wavelength (395 nm measured).");
  fEsrCutoffCmd->SetParameterName("l", false);
  fEsrCutoffCmd->SetDefaultUnit("nm");
  fEsrCutoffCmd->SetRange("l>0.");
  fEsrCutoffCmd->AvailableForStates(G4State_PreInit);

  // The PDE commands change process-wide data (SipmPde): run them on the
  // master only, before the workers start.
  fPdeModelCmd = new G4UIcmdWithAString("/sipm/optics/pdeModel", this);
  fPdeModelCmd->SetGuidance("SiPM PDE curve: S14160-3050HS (default, "
                            "Hamamatsu datasheet, Vover 2.7 V) or generic "
                            "(old table, peak 0.40 at 420 nm). For any other "
                            "sensor use /sipm/optics/pdeFile.");
  fPdeModelCmd->SetParameterName("model", false);
  fPdeModelCmd->SetCandidates("S14160-3050HS generic");
  fPdeModelCmd->AvailableForStates(G4State_PreInit);
  fPdeModelCmd->SetToBeBroadcasted(false);

  fPdeFileCmd = new G4UIcmdWithAString("/sipm/optics/pdeFile", this);
  fPdeFileCmd->SetGuidance("Load a PDE curve: lines 'wavelength_nm PDE' "
                           "(fraction or %), '#' comments.");
  fPdeFileCmd->SetParameterName("path", false);
  fPdeFileCmd->AvailableForStates(G4State_PreInit);
  fPdeFileCmd->SetToBeBroadcasted(false);

  fPdeWindowCmd = new G4UIcmdWithABool("/sipm/optics/pdeWindowCorrection", this);
  fPdeWindowCmd->SetGuidance("Divide the datasheet PDE by (1 - R) of the "
                             "air -> window surface, which Geant4 simulates "
                             "itself (default true).");
  fPdeWindowCmd->SetParameterName("on", false);
  fPdeWindowCmd->AvailableForStates(G4State_PreInit);

  fOvervoltageCmd = new G4UIcmdWithADouble("/sipm/optics/sipmOvervoltage", this);
  fOvervoltageCmd->SetGuidance("Overvoltage in V: scales the PDE by the "
                               "S14160-3050HS datasheet PDE(450 nm) vs "
                               "overvoltage, relative to 2.7 V (1.69-3.21 V).");
  fOvervoltageCmd->SetParameterName("V", false);
  fOvervoltageCmd->SetRange("V>0.");
  fOvervoltageCmd->AvailableForStates(G4State_PreInit);
  fOvervoltageCmd->SetToBeBroadcasted(false);
}

SipmBarOpticsMessenger::~SipmBarOpticsMessenger()
{
  for (auto* c : {&fEJ200, &fEJ204}) {
    delete c->yield; delete c->riseTime; delete c->decayTime;
    delete c->birks; delete c->absLength; delete c->dir;
  }
  delete fDispersionCmd; delete fSelfAbsCmd; delete fWlsQYCmd;
  delete fWlsEdgeCmd; delete fRoughnessCmd; delete fPdeScaleCmd;
  delete fGlueIndexCmd; delete fWindowIndexCmd; delete fFaceGapCmd;
  delete fFaceReflCmd; delete fTeflonModelCmd; delete fTeflonIndexCmd;
  delete fTeflonRoughCmd; delete fEsrReflCmd; delete fEsrCutoffCmd;
  delete fPdeModelCmd; delete fPdeFileCmd; delete fPdeWindowCmd;
  delete fOvervoltageCmd;
  delete fBirksEnableCmd; delete fDecayEnableCmd;
  delete fEmissionModelCmd; delete fCascadeTauCmd; delete fSptrSigmaCmd;
  delete fDir;
}

void SipmBarOpticsMessenger::SetNewValue(G4UIcommand* command, G4String value)
{
  using T = SipmBarDetectorConstruction;
  const std::pair<PerScint*, T::ScintType> sets[] = {
    {&fEJ200, T::kEJ200}, {&fEJ204, T::kEJ204}};
  for (const auto& [c, type] : sets) {
    auto& o = fDetector->Optics(type);
    if (command == c->yield) {
      o.yield = c->yield->GetNewDoubleValue(value) / CLHEP::MeV; return;
    }
    if (command == c->riseTime) {
      o.riseTime = c->riseTime->GetNewDoubleValue(value); return;
    }
    if (command == c->decayTime) {
      o.decayTime = c->decayTime->GetNewDoubleValue(value); return;
    }
    if (command == c->birks) {
      o.birks = c->birks->GetNewDoubleValue(value) * CLHEP::mm / CLHEP::MeV;
      return;
    }
    if (command == c->absLength) {
      o.absLength = c->absLength->GetNewDoubleValue(value); return;
    }
  }
  if      (command == fDispersionCmd)
    fDetector->SetDispersion(fDispersionCmd->GetNewBoolValue(value));
  else if (command == fSelfAbsCmd)
    fDetector->SetSelfAbsorption(fSelfAbsCmd->GetNewBoolValue(value));
  else if (command == fBirksEnableCmd)
    fDetector->SetBirksEnabled(fBirksEnableCmd->GetNewBoolValue(value));
  else if (command == fDecayEnableCmd)
    fDetector->SetDecayEnabled(fDecayEnableCmd->GetNewBoolValue(value));
  else if (command == fEmissionModelCmd)
    fDetector->SetCascadeEmission(value == "cascade4");
  else if (command == fCascadeTauCmd) {
    std::istringstream is(value);
    std::array<G4double, 4> t{};
    G4String unitName;
    is >> t[0] >> t[1] >> t[2] >> t[3] >> unitName;
    const G4double u = G4UIcommand::ValueOf(unitName.empty() ? "ps"
                                                             : unitName);
    for (auto& x : t) x *= u;
    fDetector->SetCascadeTaus(t);
  }
  else if (command == fSptrSigmaCmd)
    fDetector->SetSptrSigma(fSptrSigmaCmd->GetNewDoubleValue(value));
  else if (command == fWlsQYCmd)
    fDetector->SetWlsQuantumYield(fWlsQYCmd->GetNewDoubleValue(value));
  else if (command == fWlsEdgeCmd)
    fDetector->SetWlsEdgeWidth(fWlsEdgeCmd->GetNewDoubleValue(value));
  else if (command == fRoughnessCmd)
    fDetector->SetFaceRoughness(fRoughnessCmd->GetNewDoubleValue(value));
  else if (command == fPdeScaleCmd)
    fDetector->SetPdeScale(fPdeScaleCmd->GetNewDoubleValue(value));
  else if (command == fGlueIndexCmd)
    fDetector->SetGlueRIndex(fGlueIndexCmd->GetNewDoubleValue(value));
  else if (command == fWindowIndexCmd)
    fDetector->SetSipmWindowRIndex(fWindowIndexCmd->GetNewDoubleValue(value));
  else if (command == fFaceGapCmd)
    fDetector->SetFaceGap(fFaceGapCmd->GetNewDoubleValue(value));
  else if (command == fFaceReflCmd)
    fDetector->SetFaceReflector(value);
  else if (command == fTeflonModelCmd)
    fDetector->SetTeflonFresnel(value == "fresnel");
  else if (command == fTeflonIndexCmd)
    fDetector->SetTeflonIndex(fTeflonIndexCmd->GetNewDoubleValue(value));
  else if (command == fTeflonRoughCmd)
    fDetector->SetTeflonRoughness(fTeflonRoughCmd->GetNewDoubleValue(value));
  else if (command == fEsrReflCmd)
    fDetector->SetEsrReflectivity(fEsrReflCmd->GetNewDoubleValue(value));
  else if (command == fEsrCutoffCmd)
    fDetector->SetEsrCutoff(fEsrCutoffCmd->GetNewDoubleValue(value));
  else if (command == fPdeModelCmd)
    SipmPde::SetModel(value);
  else if (command == fPdeFileCmd)
    SipmPde::LoadFile(value);
  else if (command == fPdeWindowCmd)
    fDetector->SetPdeWindowCorrection(fPdeWindowCmd->GetNewBoolValue(value));
  else if (command == fOvervoltageCmd)
    SipmPde::SetOvervoltage(fOvervoltageCmd->GetNewDoubleValue(value));
}