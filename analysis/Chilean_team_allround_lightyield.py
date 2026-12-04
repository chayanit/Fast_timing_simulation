#!/usr/bin/env python3
"""Light yield of one all-round Chilean_team setup: photons PRODUCED in the tile per
muon (scintillation, Cherenkov off; re-emissions not counted) and photons
DETECTED (p.e.) by the 3x3 mm SiPM per muon.
    python analysis/Chilean_team_allround_lightyield.py [paint_all|mirror_all|mirror_all_R0955]"""
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
case = sys.argv[1] if len(sys.argv) > 1 else "paint_all"
LABEL = {"paint_all": ("paint on ALL faces (R 0.955), no mirror", "#257de0"),
         "mirror_all": ("mirror on ALL faces (R 0.80), 10 µm air", "#f47230"),
         "mirror_all_R0955": ("mirror on ALL faces (R 0.955), 10 µm air", "#00b894")}[case]
R = os.path.join(PROJ, "results_Chilean_team_hex20_allround")
t = uproot.open(f"{R}/{case}/simulation/{case}.root")["sipm"]
prod = t["producedPhotons"].array(library="np").astype(float)
pe = t["totalPhotons"].array(library="np").astype(float)
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
    "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "axes.axisbelow": True, "legend.frameon": False, "savefig.dpi": 180})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.2))
a1.hist(prod, bins=np.arange(8000, 40001, 250), histtype="step", lw=2, color=LABEL[1])
a1.set_xlabel("scintillation photons produced in the tile per muon")
a1.set_title(f"produced: mean {prod.mean():,.0f}, median {np.median(prod):,.0f}", loc="left", fontsize=12)
a2.hist(pe, bins=np.linspace(0, 1.05 * np.percentile(pe, 99.5), 101), histtype="step", lw=2, color=LABEL[1])
a2.set_xlabel("detected photons (p.e.) per muon, one 3×3 mm SiPM")
a2.set_title(f"detected: mean {pe.mean():.0f} p.e., median {np.median(pe):.0f} p.e. "
             f"({100 * pe.sum() / prod.sum():.2f} % of produced)", loc="left", fontsize=12)
for ax in (a1, a2):
    ax.set_ylabel("number of muons")
fig.suptitle(f"Light yield, {LABEL[0]}: 2 cm hexagonal tile, 10 mm EJ-204, "
             f"10 GeV muons ({len(pe):,}), Cherenkov off", x=0.01, ha="left", fontsize=13)
fig.tight_layout()
out = f"{R}/summary/light_yield_{case}.png"
fig.savefig(out)
print(f"produced mean {prod.mean():.0f} median {np.median(prod):.0f} 5-95% {np.percentile(prod,5):.0f}-{np.percentile(prod,95):.0f}; "
      f"detected mean {pe.mean():.1f} median {np.median(pe):.0f} 5-95% {np.percentile(pe,5):.0f}-{np.percentile(pe,95):.0f}; ratio {100*pe.sum()/prod.sum():.2f}%")
print("wrote", out)
