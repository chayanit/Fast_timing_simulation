#include "SipmPde.hh"

#include <G4Exception.hh>

#include <algorithm>
#include <fstream>
#include <sstream>
#include <utility>
#include <vector>

namespace
{
using Curve = std::vector<std::pair<G4double, G4double>>;   // nm, fraction

// Generic table (not a datasheet curve).
const Curve kGeneric = {
  {300, 0.00}, {350, 0.05}, {380, 0.15}, {400, 0.30}, {420, 0.40},
  {450, 0.38}, {500, 0.25}, {550, 0.12}, {600, 0.05}, {650, 0.02},
  {700, 0.00}};

// Hamamatsu S14160-3050HS, Vover = 2.7 V, Ta = 25 C (datasheet KAPD1064E),
// without crosstalk and afterpulses. Same numbers as
// data/pde_S14160-3050HS.txt.
const Curve kS14160_3050HS = {
  {279.1, 0.0190}, {280, 0.0206}, {282, 0.0247}, {284, 0.0292}, {286, 0.0345}, {288, 0.0412},
  {290, 0.0520}, {292, 0.1003}, {294, 0.1663}, {296, 0.2081}, {298, 0.2381}, {300, 0.2609},
  {302, 0.2786}, {304, 0.2923}, {306, 0.3030}, {308, 0.3118}, {310, 0.3194}, {315, 0.3346},
  {320, 0.3465}, {325, 0.3562}, {330, 0.3644}, {335, 0.3719}, {340, 0.3795}, {345, 0.3882},
  {350, 0.3927}, {355, 0.3955}, {360, 0.3983}, {365, 0.4023}, {370, 0.4092}, {375, 0.4219},
  {380, 0.4353}, {385, 0.4464}, {390, 0.4561}, {395, 0.4646}, {400, 0.4723}, {405, 0.4792},
  {410, 0.4854}, {415, 0.4908}, {420, 0.4956}, {425, 0.4997}, {430, 0.5031}, {435, 0.5057},
  {440, 0.5076}, {445, 0.5086}, {450, 0.5088}, {455, 0.5084}, {460, 0.5075}, {465, 0.5058},
  {470, 0.5031}, {475, 0.4991}, {480, 0.4936}, {485, 0.4866}, {490, 0.4783}, {495, 0.4691},
  {500, 0.4595}, {505, 0.4499}, {510, 0.4404}, {515, 0.4312}, {520, 0.4222}, {525, 0.4135},
  {530, 0.4049}, {535, 0.3966}, {540, 0.3883}, {545, 0.3802}, {550, 0.3723}, {555, 0.3644},
  {560, 0.3566}, {565, 0.3488}, {570, 0.3412}, {575, 0.3336}, {580, 0.3261}, {585, 0.3187},
  {590, 0.3113}, {595, 0.3039}, {600, 0.2967}, {605, 0.2894}, {610, 0.2822}, {615, 0.2751},
  {620, 0.2680}, {625, 0.2610}, {630, 0.2540}, {635, 0.2471}, {640, 0.2402}, {645, 0.2333},
  {650, 0.2266}, {655, 0.2202}, {660, 0.2140}, {665, 0.2080}, {670, 0.2023}, {675, 0.1967},
  {680, 0.1913}, {685, 0.1861}, {690, 0.1810}, {695, 0.1761}, {700, 0.1713}, {705, 0.1666},
  {710, 0.1620}, {715, 0.1576}, {720, 0.1532}, {725, 0.1490}, {730, 0.1448}, {735, 0.1407},
  {740, 0.1367}, {745, 0.1328}, {750, 0.1290}, {755, 0.1252}, {760, 0.1215}, {765, 0.1179},
  {770, 0.1144}, {775, 0.1109}, {780, 0.1074}, {785, 0.1041}, {790, 0.1008}, {795, 0.0975},
  {800, 0.0943}, {805, 0.0911}, {810, 0.0880}, {815, 0.0850}, {820, 0.0820}, {825, 0.0790},
  {830, 0.0761}, {835, 0.0732}, {840, 0.0704}, {845, 0.0676}, {850, 0.0648}, {855, 0.0621},
  {860, 0.0594}, {865, 0.0568}, {870, 0.0542}, {875, 0.0516}, {880, 0.0491}, {885, 0.0466},
  {890, 0.0442}, {895, 0.0417}, {900, 0.0394}};
const char* kS14160Source =
  "Hamamatsu datasheet KAPD1064E, Vover 2.7 V, peak 0.509 at 448 nm";

// PDE at 450 nm vs overvoltage, same datasheet (figure KAPDB0430EA), for
// /sipm/optics/sipmOvervoltage. Only 1.69-3.21 V is given.
const Curve kS14160_OV = {
  {1.69, 0.3790}, {1.8, 0.3988}, {1.9, 0.4159}, {2, 0.4318}, {2.1, 0.4465}, {2.2, 0.4599}, {2.3, 0.4718}, {2.4, 0.4823}, {2.5, 0.4914}, {2.6, 0.4995}, {2.7, 0.5068}, {2.8, 0.5133}, {2.9, 0.5192}, {3, 0.5246}, {3.1, 0.5295}, {3.21, 0.5344}};

struct State {
  G4String name   = "S14160-3050HS";
  G4String source = kS14160Source;
  Curve    curve  = kS14160_3050HS;
  G4double ovScale = 1.;
  G4double ov      = 2.7;
  G4bool   windowCorr  = true;
  G4double windowIndex = 1.57;
};
State& S() { static State s; return s; }

// Linear interpolation in a curve; 0 outside it.
G4double Interp(const Curve& c, G4double x)
{
  if (c.empty() || x < c.front().first || x > c.back().first) return 0.;
  for (std::size_t i = 0; i + 1 < c.size(); ++i)
    if (x <= c[i + 1].first) {
      const G4double t = (x - c[i].first) / (c[i + 1].first - c[i].first);
      return c[i].second + t * (c[i + 1].second - c[i].second);
    }
  return c.back().second;
}
}  // namespace

namespace SipmPde
{
void SetModel(const G4String& name)
{
  if (name == "S14160-3050HS") {
    S().name = name;
    S().source = kS14160Source;
    S().curve = kS14160_3050HS;
  } else if (name == "generic") {
    S().name = "generic";
    S().source = "built-in generic table (peak 0.40 at 420 nm)";
    S().curve = kGeneric;
  } else if (name == "file") {
    if (S().name != "file")
      G4Exception("SipmPde::SetModel", "Pde01", JustWarning,
                  "pdeModel file: give the curve with /sipm/optics/pdeFile "
                  "(that command selects the file model by itself).");
  } else {
    G4ExceptionDescription ed;
    ed << "Unknown PDE model '" << name << "'. Use S14160-3050HS, generic, or "
       << "/sipm/optics/pdeFile <path> for a datasheet curve.";
    G4Exception("SipmPde::SetModel", "Pde02", FatalException, ed);
  }
}

void LoadFile(const G4String& path)
{
  std::ifstream in(path);
  if (!in) {
    G4ExceptionDescription ed;
    ed << "Cannot open PDE file '" << path << "'.";
    G4Exception("SipmPde::LoadFile", "Pde03", FatalException, ed);
    return;
  }
  Curve c;
  std::string line;
  while (std::getline(in, line)) {
    const auto hash = line.find('#');
    if (hash != std::string::npos) line.erase(hash);
    std::replace(line.begin(), line.end(), ',', ' ');
    std::istringstream ss(line);
    G4double nm, v;
    if (ss >> nm >> v) c.emplace_back(nm, v);
  }
  std::sort(c.begin(), c.end());
  G4double vmax = 0.;
  for (const auto& p : c) vmax = std::max(vmax, p.second);
  if (c.size() < 2 || vmax <= 0.) {
    G4ExceptionDescription ed;
    ed << "PDE file '" << path << "' needs at least two lines "
       << "'wavelength_nm PDE' with PDE > 0.";
    G4Exception("SipmPde::LoadFile", "Pde04", FatalException, ed);
    return;
  }
  if (vmax > 1.) for (auto& p : c) p.second /= 100.;   // given in %
  S().name = "file";
  S().source = path;
  S().curve = std::move(c);
}

void SetWindowCorrection(G4bool on, G4double windowIndex)
{
  S().windowCorr = on;
  S().windowIndex = windowIndex;
}

G4double WindowFactor()
{
  if (!S().windowCorr) return 1.;
  const G4double n = S().windowIndex;
  const G4double r = (n - 1.) / (n + 1.);
  return 1. / (1. - r * r);
}

void SetOvervoltage(G4double ov)
{
  const Curve& c = kS14160_OV;
  if (ov < c.front().first - 1e-9 || ov > c.back().first + 1e-9) {
    G4ExceptionDescription ed;
    ed << "sipmOvervoltage " << ov << " V is outside the range of the "
       << "datasheet curve (" << c.front().first << " - " << c.back().first
       << " V). Set /sipm/optics/pdeScale by hand instead.";
    G4Exception("SipmPde::SetOvervoltage", "Pde05", FatalException, ed);
    return;
  }
  S().ov = ov;
  S().ovScale = Interp(c, ov) / Interp(c, 2.7);
}

G4double OvervoltageScale() { return S().ovScale; }

G4double DatasheetValue(G4double nm) { return Interp(S().curve, nm); }

G4double Value(G4double nm)
{
  return DatasheetValue(nm) * WindowFactor() * S().ovScale;
}

G4String Describe()
{
  G4double peak = 0., peakNm = 0.;
  for (const auto& p : S().curve)
    if (p.second > peak) { peak = p.second; peakNm = p.first; }
  std::ostringstream o;
  o << S().name << " (" << S().source << "), peak " << peak << " at "
    << peakNm << " nm, window correction x" << WindowFactor();
  if (S().ovScale != 1.)
    o << ", overvoltage " << S().ov << " V: x" << S().ovScale;
  return o.str();
}
}  // namespace SipmPde