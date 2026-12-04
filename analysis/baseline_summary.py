#!/usr/bin/env python3
"""
Summary of the baseline strip run (macros/runs/baseline_strip/baseline_batch.mac).

    ML_env
    python analysis/baseline_summary.py [results_baseline/baseline_batch.root]

Writes summary.txt and two PNGs next to the ROOT file. "p.e." = detected
photons (after the SiPM PDE); no electronics, noise or SiPM time jitter.
SiPMs 0..7 run along y; 3 and 4 are at the centre, 0 and 7 at the ends.
"""

import os
import sys

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

path = sys.argv[1] if len(sys.argv) > 1 else "results_baseline/baseline_batch.root"
out = os.path.dirname(path) or "."
NSIPM = 8
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE = "#257de0", "#f47230"
plt.rcParams.update({
    "font.size": 11, "text.color": INK, "axes.labelcolor": INK,
    "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.axisbelow": True, "legend.frameon": False, "savefig.dpi": 180,
})

t = uproot.open(path)["sipm"]
n = t.num_entries
total = t["totalPhotons"].array(library="np").astype(float)
produced = t["producedPhotons"].array(library="np").astype(float)
pe = np.stack([t[f"sipm{i}_photons"].array(library="np") for i in range(NSIPM)], 1)
times = [ak.to_numpy(ak.flatten(t[f"sipm{i}_photonTimes_ns"].array()))
         for i in range(NSIPM)]
assert (pe.sum(1) == total).all()

lines = [f"events (muons): {n}",
         f"produced photons per muon: mean {produced.mean():.0f}",
         f"total p.e. per muon (8 SiPMs): mean {total.mean():.1f} "
         f"+- {total.std(ddof=1)/np.sqrt(n):.1f}, median {np.median(total):.0f}",
         f"detected / produced: {100*total.sum()/produced.sum():.2f} %", "",
         f"{'SiPM':<5}{'mean p.e.':>10}{'median':>8}{'no hit':>8}"
         f"{'arrival 10/50/90 % [ns]':>28}{'1st photon, median [ns]':>26}"]
for i in range(NSIPM):
    first = t[f"sipm{i}_firstTime_ns"].array(library="np")
    q = np.percentile(times[i], [10, 50, 90])
    lines.append(f"{i:<5}{pe[:, i].mean():>10.1f}{np.median(pe[:, i]):>8.0f}"
                 f"{100*(pe[:, i] == 0).mean():>7.2f}%"
                 f"{q[0]:>12.2f} /{q[1]:>5.2f} /{q[2]:>5.2f}"
                 f"{np.nanmedian(first):>26.3f}")
text = "\n".join(lines)
with open(os.path.join(out, "summary.txt"), "w") as fh:
    fh.write(text + "\n")
print(text)

# ---- p.e. per SiPM -------------------------------------------------------
fig, ax = plt.subplots(figsize=(7.5, 4.4))
mean = pe.mean(0)
ax.bar(range(NSIPM), mean, width=0.7, color=BLUE)
for i, v in enumerate(mean):
    ax.annotate(f"{v:.0f}", (i, v), textcoords="offset points", xytext=(0, 3),
                ha="center", fontsize=10, color=INK2)
ax.set_xlabel("SiPM number along the strip (3 and 4 = centre)")
ax.set_ylabel("mean p.e. per muon")
ax.set_title("Light per SiPM, muons over the whole tile face", loc="left",
             fontsize=12)
ax.grid(axis="x", visible=False)
fig.tight_layout()
fig.savefig(os.path.join(out, "pe_per_sipm.png"))

# ---- arrival times: all 8 SiPMs in one plot, then one plot per SiPM ------
# Colours: the 8 categorical slots in fixed order (SiPM i always has the same
# colour); line styles as well, because 8 overlapping curves cannot be told
# apart by colour alone.
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600",
          "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
STYLES = ["-", "--", ":", "-."] * 2
Y_MM = [-10.5 + 3.0 * i for i in range(NSIPM)]   # SiPM centres along y
RANGES = ((10.0, 0.1), (2.0, 0.010))             # (range ns, bin width ns)

def density(i, hi, width):
    bins = np.linspace(0, hi, int(round(hi / width)) + 1)
    h, _ = np.histogram(times[i], bins)
    return bins, h                               # photons per bin, all muons

dens = {(i, r): density(i, *r) for i in range(NSIPM) for r in RANGES}
avg = {r: (dens[(0, r)][0], np.mean([dens[(i, r)][1] for i in range(NSIPM)], 0))
       for r in RANGES}
ymax = {r: 1.08 * max(dens[(i, r)][1].max() for i in range(NSIPM)) for r in RANGES}

def peak_time(i):
    """Most likely arrival time: maximum of the 0-10 ns histogram (100 ps
    bins), refined with a parabola through that bin and its two neighbours."""
    bins, d = dens[(i, RANGES[0])]
    k = int(np.clip(np.argmax(d), 1, len(d) - 2))
    y0, y1, y2 = d[k - 1], d[k], d[k + 1]
    shift = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) if y0 - 2 * y1 + y2 else 0.
    return 0.5 * (bins[k] + bins[k + 1]) + shift * (bins[1] - bins[0])

def panel_titles(axes):
    for ax, (hi, width) in zip(axes, RANGES):
        ax.set_xlabel("arrival time at the SiPM [ns]")
        ax.set_ylabel("number of detected photons")
        ax.set_title(f"0-{hi:g} ns, bins of {width*1000:g} ps", loc="left",
                     fontsize=12)
        ax.set_ylim(0, ymax[(hi, width)])

fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
for ax, r in zip(axes, RANGES):
    for i in range(NSIPM):
        bins, d = dens[(i, r)]
        ax.stairs(d, bins, baseline=None, lw=1.5, color=COLORS[i], ls=STYLES[i],
                  label=f"SiPM {i}")
panel_titles(axes)
axes[0].legend(ncol=2, fontsize=9)
fig.suptitle("Arrival time, all 8 SiPMs (3 and 4 at the centre, 0 and 7 at "
             "the ends)", x=0.01, ha="left", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(out, "arrival_times_all.png"))
plt.close(fig)

for i in range(NSIPM):
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    for ax, r in zip(axes, RANGES):
        bins, d = dens[(i, r)]
        ax.stairs(avg[r][1], avg[r][0], baseline=None, lw=1.5, color=INK2, ls="--",
                  label="average of all 8")
        ax.stairs(d, bins, baseline=None, lw=2, color=COLORS[i], label=f"SiPM {i}")
    panel_titles(axes)
    axes[0].legend(fontsize=10)
    fig.suptitle(f"SiPM {i}: {pe[:, i].mean():.0f} p.e. per muon, peak arrival "
                 f"time {peak_time(i):.2f} ns", x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(out, f"arrival_times_sipm{i}.png"))
    plt.close(fig)
