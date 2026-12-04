#!/usr/bin/env python3
"""
Photons PRODUCED in the tile per muon (branch producedPhotons: every optical
photon created, re-emissions by self-absorption not counted), Chilean_team 2 cm hex
tile, Cherenkov OFF -> pure scintillation. One curve per side finish.

    ML_env
    python analysis/Chilean_team_produced_photons.py [results_Chilean_team_hex20_noCherenkov]
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.abspath(sys.argv[1] if len(sys.argv) > 1
                    else os.path.join(PROJ, "results_Chilean_team_hex20_noCherenkov"))
FINISH = [("paint", "white diffuse paint", "#257de0", "-"),
          ("sheet", "specular reflector sheet", "#f47230", "--"),
          ("teflon", "Teflon wrap", "#00b894", ":")]
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({
    "font.size": 11, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "axes.axisbelow": True, "legend.frameon": False, "savefig.dpi": 180})

data = {}
for key, *_ in FINISH:
    f = os.path.join(R, key, f"{key}.root")
    t = uproot.open(f)["sipm"]
    data[key] = t["producedPhotons"].array(library="np").astype(float)
    log = open(os.path.join(R, key, "log.txt")).read()
    assert "Cherenkov off" in log, f"{f}: not a Cherenkov-off run"

fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.2))
core = np.arange(8000, 40001, 250)
full = np.arange(0, max(v.max() for v in data.values()) + 2000, 1000)
lines = []
for key, label, col, ls in FINISH:
    v = data[key]
    lab = (f"{label}: mean {v.mean():,.0f}, median {np.median(v):,.0f}")
    a1.hist(v, bins=core, histtype="step", lw=2, color=col, ls=ls, label=lab)
    a2.hist(v, bins=full, histtype="step", lw=2, color=col, ls=ls, label=label)
    lines.append(f"{key:7s} n={len(v)}  mean {v.mean():8.0f}  median {np.median(v):8.0f}  "
                 f"5-95% {np.percentile(v, 5):6.0f}-{np.percentile(v, 95):6.0f}  "
                 f"max {v.max():8.0f}  >40k {100 * np.mean(v > 40000):.2f}%")

a1.set_title("8,000-40,000 photons, bins of 250", loc="left", fontsize=12)
a2.set_title("full range, bins of 1,000, log scale", loc="left", fontsize=12)
a2.set_yscale("log")
for ax in (a1, a2):
    ax.set_xlabel("scintillation photons produced in the tile per muon")
    ax.set_ylabel("number of muons")
a1.legend(fontsize=9, loc="upper right")
fig.suptitle("Chilean_team 2 cm hexagonal tile, 10 mm EJ-204, 10 GeV muons (10,000 per finish), "
             "Cherenkov off", x=0.01, ha="left", fontsize=13)
fig.tight_layout()
out = os.path.join(R, "produced_photons.png")
fig.savefig(out)
open(os.path.join(R, "produced_photons.txt"), "w").write(
    "Photons produced in the tile per muon (scintillation only, Cherenkov off;\n"
    "re-emissions after self-absorption not counted)\n" + "\n".join(lines) + "\n")
print("\n".join(lines))
print("wrote", out)
