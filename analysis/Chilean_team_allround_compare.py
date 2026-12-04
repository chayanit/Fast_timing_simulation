#!/usr/bin/env python3
"""
Chilean_team 2 cm tile, Cherenkov OFF: the two ALL-ROUND setups (paint on every
face; mirror on every face behind 10 um of air) next to the three earlier
edge-only finishes (paint / sheet / Teflon on the sides, 80 % mirror in
contact on top and bottom).

Writes results_Chilean_team_hex20_allround/summary/{pe_per_muon,arrival_times_all,
arrival_times_<case>}.png, summary.txt, summary.csv and the folder README.md.

    ML_env
    python analysis/Chilean_team_allround_compare.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NEW = os.path.join(PROJ, "results_Chilean_team_hex20_allround")
OLD = os.path.join(PROJ, "results_Chilean_team_hex20_noCherenkov")
OUT = os.path.join(NEW, "summary")
os.makedirs(OUT, exist_ok=True)

# key: (label, colour = fixed categorical order, line style, ntuple, timing csv)
CASES = {
    "paint": ("edges paint, faces mirror 0.80", "#257de0", "-",
              f"{OLD}/paint/paint.root",
              f"{PROJ}/results_leak_fixed/Chilean_team_hex20/cherenkov_off/paint/timing"),
    "sheet": ("edges sheet, faces mirror 0.80", "#f47230", "--",
              f"{OLD}/sheet/sheet.root", f"{OLD}/sheet/timing_DLED0.58ns"),
    "teflon": ("edges Teflon, faces mirror 0.80", "#00b894", "-.",
               f"{OLD}/teflon/teflon.root", f"{OLD}/teflon/timing_DLED0.58ns"),
    "paint_all": ("paint on ALL faces (R 0.955), no mirror", "#257de0", "-",
                  f"{NEW}/paint_all/simulation/paint_all.root", f"{NEW}/paint_all/timing"),
    "mirror_all": ("mirror on ALL faces (R 0.80), 10 µm air", "#f47230", "--",
                   f"{NEW}/mirror_all/simulation/mirror_all.root", f"{NEW}/mirror_all/timing"),
    "mirror_all_R0955": ("mirror on ALL faces (R 0.955), 10 µm air", "#00b894", "-.",
                         f"{NEW}/mirror_all_R0955/simulation/mirror_all_R0955.root",
                         f"{NEW}/mirror_all_R0955/timing"),
}
# plots: only the two all-round setups (the edge-only finishes stay in the table)
PLOT = ("paint_all", "mirror_all", "mirror_all_R0955")
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({
    "font.size": 11, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "axes.axisbelow": True, "legend.frameon": False, "savefig.dpi": 180})

D = {}
for k, (lab, col, ls, root, tdir) in CASES.items():
    if not os.path.exists(root):
        print(f"missing {root}, skipped")
        continue
    t = uproot.open(root)["sipm"]
    d = {"pe": t["totalPhotons"].array(library="np").astype(float),
         "prod": t["producedPhotons"].array(library="np").astype(float),
         "times": np.concatenate(t["sipm0_photonTimes_ns"].array(library="np"))}
    f = os.path.join(tdir, "T_perSiPM.csv")
    if os.path.exists(f):
        r = list(csv.DictReader(open(f)))[0]
        d["t"] = {x: float(r[x]) if r[x] else np.nan
                  for x in ("medianT_ns", "sigma68Raw_ps", "sigma68Corr_ps")}
        log = os.path.join(tdir, "timing.log")
        d["walkWarn"] = open(log).read().count("!!!") if os.path.exists(log) else 0
    D[k] = d

# ---- light per muon ---------------------------------------------------------
P = [k for k in PLOT if k in D]
hi = 1.05 * max(np.percentile(D[k]["pe"], 99.5) for k in P)
bins = np.linspace(0, hi, 121)
fig, ax = plt.subplots(figsize=(11, 6.5))
for k in P:
    d = D[k]
    lab, col, ls, *_ = CASES[k]
    ax.hist(d["pe"], bins=bins, histtype="step", lw=2, color=col, ls=ls,
            label=f"{lab}: mean {d['pe'].mean():.0f} p.e.")
ax.set_xlabel("detected photons (p.e.) per muon, one 3×3 mm SiPM")
ax.set_ylabel("number of muons")
ax.set_title("Light collected, 2 cm hexagonal tile, EJ-204, Cherenkov off, 10,000 muons each",
             loc="left", fontsize=12)
ax.legend(fontsize=10)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "pe_per_muon.png"))
plt.close(fig)

# ---- arrival times ----------------------------------------------------------
RANGES = ((10.0, 0.1), (2.0, 0.010))
H = {(k, r): np.histogram(d["times"], np.linspace(0, r[0], int(round(r[0] / r[1])) + 1))
     for k, d in D.items() for r in RANGES}


def peak_time(k):
    h, b = H[(k, RANGES[0])]
    i = int(np.clip(np.argmax(h), 1, len(h) - 2))
    y0, y1, y2 = h[i - 1], h[i], h[i + 1]
    den = y0 - 2 * y1 + y2
    return 0.5 * (b[i] + b[i + 1]) + (0.5 * (y0 - y2) / den if den else 0.) * (b[1] - b[0])


def axes_style(axes):
    for ax, (top, w) in zip(axes, RANGES):
        ax.set_xlabel("arrival time at the SiPM [ns]")
        ax.set_ylabel("number of detected photons")
        ax.set_title(f"0-{top:g} ns, bins of {w * 1000:g} ps", loc="left", fontsize=12)


fig, axes = plt.subplots(1, 2, figsize=(14, 5))
for ax, r in zip(axes, RANGES):
    for k in P:
        h, b = H[(k, r)]
        ax.stairs(h, b, baseline=None, lw=1.8, color=CASES[k][1], ls=CASES[k][2],
                  label=CASES[k][0])
axes_style(axes)
axes[0].legend(fontsize=9)
fig.suptitle("Arrival time: paint on all faces vs mirror on all faces, R 0.80 and 0.955 (Cherenkov off)", x=0.01, ha="left", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "arrival_times_paint_vs_mirror.png"))
plt.close(fig)

for k in PLOT:
    if k not in D:
        continue
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    for ax, r in zip(axes, RANGES):
        h, b = H[(k, r)]
        ax.stairs(h, b, baseline=None, lw=2, color=CASES[k][1])
    axes_style(axes)
    fig.suptitle(f"{CASES[k][0]}: {D[k]['pe'].mean():.0f} p.e. per muon, "
                 f"peak arrival time {peak_time(k):.2f} ns", x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"arrival_times_{k}.png"))
    plt.close(fig)

# ---- tables -----------------------------------------------------------------
rows = []
ref = D["paint"]["pe"].mean() if "paint" in D else np.nan
for k, d in D.items():
    q = np.percentile(d["times"], [10, 50, 90])
    t = d.get("t", {})
    rows.append(dict(
        case=k, setup=CASES[k][0], mean_pe=d["pe"].mean(),
        sem_pe=d["pe"].std(ddof=1) / np.sqrt(len(d["pe"])), median_pe=np.median(d["pe"]),
        ratio_to_edge_paint=d["pe"].mean() / ref,
        detected_over_produced_pct=100 * d["pe"].sum() / d["prod"].sum(),
        peak_arrival_ns=peak_time(k), t10_ns=q[0], t50_ns=q[1], t90_ns=q[2],
        sigma68_raw_ps=t.get("sigma68Raw_ps", np.nan),
        sigma68_walkcorr_ps=t.get("sigma68Corr_ps", np.nan),
        walk_fit_warnings=d.get("walkWarn", np.nan)))
with open(os.path.join(OUT, "summary.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

tab = ["| setup | mean p.e. | ratio to edge paint | detected/produced | peak arrival | 10/50/90 % arrival | σ68 raw | σ68 walk-corr. |",
       "|---|---|---|---|---|---|---|---|"]
for r in rows:
    warn = " ⚠" if r["walk_fit_warnings"] and r["walk_fit_warnings"] > 0 else ""
    tab.append(f"| {r['setup']} | {r['mean_pe']:.0f} ± {r['sem_pe']:.0f} | {r['ratio_to_edge_paint']:.2f} | "
               f"{r['detected_over_produced_pct']:.2f} % | {r['peak_arrival_ns']:.2f} ns | "
               f"{r['t10_ns']:.2f} / {r['t50_ns']:.2f} / {r['t90_ns']:.2f} ns | "
               f"{r['sigma68_raw_ps']:.1f} ps | {r['sigma68_walkcorr_ps']:.1f} ps{warn} |")
table = "\n".join(tab)
open(os.path.join(OUT, "summary.txt"), "w").write(table + "\n")
print(table)

readme = f"""# Chilean_team 2 cm tile: reflector on ALL faces (2 Dec 2026)

Three all-round setups, Cherenkov OFF, 10 000 muons each, compared with the three
earlier edge-only finishes (`results_Chilean_team_hex20_noCherenkov/`).

| case | sides | top / bottom | macro |
|---|---|---|---|
| `paint_all/` | white diffuse paint, R 0.955, in contact | same paint, in contact (no mirror) | `macros/runs/Chilean_team_hex20/Chilean_team_hex20_allpaint.mac` |
| `mirror_all/` | flat mirror, R 0.80, behind 10 µm air (no Teflon) | flat mirror, R 0.80, behind 10 µm air | `macros/runs/Chilean_team_hex20/Chilean_team_hex20_allmirror.mac` |
| `mirror_all_R0955/` | flat mirror, R 0.955, behind 10 µm air (no Teflon) | flat mirror, R 0.955, behind 10 µm air | `macros/runs/Chilean_team_hex20/Chilean_team_hex20_allmirror_R0955.mac` |

In all three, the top reflector has a hole exactly the SiPM footprint (3×3 mm), so
the SiPM is the only uncovered spot. Everything else as in the earlier Chilean_team
runs: EJ-204, 10 mm thick, side 10 mm (20 mm corner to corner), one 3×3 mm
S14160-3050HS in a 1.3 mm pocket, Birks off, rise + decay on, roughness 0,
10 GeV µ⁻ uniform over the face, seeds 20261202 1. Made with the macros only,
no code change. The 10 µm gaps are thick enough that no light leaks through
them (no frustrated total internal reflection).

Timing: TOFHIR `createWaveformsFromNtuple.py` (SiPM_25um_OV4,
**DLED 0.58 ns**) + `DeltaT_timing_resolution.py --thrDAC 5 --walkFunc twfit`. The three
edge-only rows use timing at the same settings (edge paint:
`results_leak_fixed/.../cherenkov_off/paint/timing`, identical simulation;
sheet/Teflon: `results_Chilean_team_hex20_noCherenkov/<finish>/timing_DLED0.58ns`).
⚠ = the walk fit partly or fully failed (the walk fit is set up for up to
900 p.e.); then only the raw σ68 is reliable. Timings are lower limits (no
SiPM single-photon jitter, noise, dark counts).

## Results
{table}

Plots in `summary/`: `pe_per_muon.png`, `arrival_times_paint_vs_mirror.png`,
`arrival_times_paint_all.png`, `arrival_times_mirror_all.png`,
`arrival_times_mirror_all_R0955.png`, `light_yield_<case>.png` (produced vs detected light).

## Folders
```
results_Chilean_team_hex20_allround/
├── README.md, run_progress.log
├── summary/                 plots + summary.txt / summary.csv
├── paint_all/  simulation/ (run.mac, macros copy, log.txt, paint_all.root, threads/)
│               timing/     (tofhir.cfg, waveforms ROOT file, timing.log, DeltaT_timing_resolution plots/csv)
├── mirror_all/ same
└── mirror_all_R0955/ same
```
Rerun: `geant4make; thisroot; ML_env; bash analysis/run_Chilean_team_allround.sh;
python analysis/Chilean_team_allround_compare.py;
python analysis/Chilean_team_allround_lightyield.py <case>`
"""
open(os.path.join(NEW, "README.md"), "w").write(readme)
print("wrote", OUT, "and README.md")
