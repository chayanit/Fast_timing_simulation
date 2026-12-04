#!/usr/bin/env python3
"""
Paint vs sheet vs Teflon edges for the 2 cm hexagonal tile (Chilean_team prototype study).

    ML_env
    python analysis/Chilean_team_hex20_compare.py [results_Chilean_team_hex20]

Reads <results>/<case>/<case>.root written by analysis/run_Chilean_team_hex20.sh and
writes summary.txt, summary.csv and PNG plots into <results>/.

"p.e." = detected photons (after the SiPM PDE). Electronics, noise, crosstalk
and saturation are not simulated.
"""

import csv
import os
import sys

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

OUT = sys.argv[1] if len(sys.argv) > 1 else "results_Chilean_team_hex20"
HEX_SIDE = 10.0                       # mm, centre to corner
FINISH = ("paint", "sheet", "teflon")
LABEL = {"paint": "white diffuse paint", "sheet": "specular reflector sheet",
         "teflon": "Teflon wrap"}
COLOR = {"paint": "#257de0", "sheet": "#f47230", "teflon": "#00b894"}
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
VARIATIONS = [("", "baseline: R = 0.955, mirrors in contact, EJ-204"),
              ("_allphotons", "all photons reaching the SiPM (no PDE)"),
              ("_R090", "edge reflectivity 0.90"),
              ("_R098", "edge reflectivity 0.98"),
              ("_airgap", "50 um air gap under top/bottom mirrors"),
              ("_rough", "faces rough, 1.2 deg"),
              ("_rough345", "faces rough, 3.45 deg")]

plt.rcParams.update({
    "font.size": 11, "text.color": INK, "axes.labelcolor": INK,
    "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.axisbelow": True, "legend.frameon": False, "savefig.dpi": 180,
})


def load(case, times=False):
    path = os.path.join(OUT, case, case + ".root")
    if not os.path.exists(path):
        return None
    t = uproot.open(path)["sipm"]
    d = {k: t[k].array(library="np").astype(float)
         for k in ("impactX_mm", "impactY_mm", "producedPhotons", "totalPhotons")}
    if times:
        d["times"] = ak.to_numpy(ak.flatten(t["sipm0_photonTimes_ns"].array()))
    return d


def stats(d):
    det, prod = d["totalPhotons"], d["producedPhotons"]
    n = len(det)
    frac = det / prod
    return dict(n=n,
                mean=det.mean(), mean_err=det.std(ddof=1) / np.sqrt(n),
                median=np.median(det), produced=prod.mean(),
                eff=frac.mean(), eff_err=frac.std(ddof=1) / np.sqrt(n))


def main():
    rows, table, lines = [], [], []
    for suffix, text in VARIATIONS:
        s = {}
        for f in FINISH:
            d = load(f + suffix)
            if d is None:
                continue
            s[f] = stats(d)
            rows.append(dict(case=f + suffix, finish=f, variation=text, **s[f]))
        if "paint" not in s:
            continue
        # detected/produced removes the Landau spread of the energy deposit
        ratio = {}
        for f in FINISH[1:]:
            if f in s:
                r = s[f]["eff"] / s["paint"]["eff"]
                ratio[f] = (r, r * np.hypot(s[f]["eff_err"] / s[f]["eff"],
                                            s["paint"]["eff_err"] / s["paint"]["eff"]))
        table.append((text, s, ratio))

    lines.append(f"{'variation':<46}" + "".join(f"{f + ' p.e.':>13}" for f in FINISH)
                 + "".join(f"{f + '/paint':>17}" for f in FINISH[1:]))
    for text, s, ratio in table:
        line = f"{text:<46}"
        line += "".join(f"{s[f]['mean']:>13.1f}" if f in s else f"{'-':>13}"
                        for f in FINISH)
        line += "".join(f"{ratio[f][0]:>9.3f} +-{ratio[f][1]:.3f}" if f in ratio
                        else f"{'-':>17}" for f in FINISH[1:])
        lines.append(line)
    extra = load("teflon_ptfe0")
    if extra is not None:
        st = stats(extra)
        rows.append(dict(case="teflon_ptfe0", finish="teflon",
                         variation="PTFE facets 0 deg", **st))
        base = next(r for r in rows if r["case"] == "teflon")
        lines.append(f"\nTeflon with 0 deg PTFE facets instead of 10 deg: "
                     f"{st['mean']:.1f} p.e., detected/produced {100*st['eff']:.3f}% "
                     f"(10 deg: {base['mean']:.1f} p.e., {100*base['eff']:.3f}%)")
    lines.append("")
    for row in rows:
        lines.append(f"{row['case']:<18} N={row['n']:<6} mean {row['mean']:8.1f} "
                     f"+- {row['mean_err']:.1f}  median {row['median']:8.1f}  "
                     f"produced {row['produced']:.0f}")

    with open(os.path.join(OUT, "summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    main_d = {f: load(f, times=True) for f in FINISH}
    if any(v is None for v in main_d.values()):
        sys.exit("a main paint/sheet/teflon result is missing")

    # ---- 1. p.e. per muon ------------------------------------------------
    fig, ax = plt.subplots(figsize=(11, 6.5))
    hi = max(np.percentile(d["totalPhotons"], 99) for d in main_d.values())
    bins = np.linspace(0, hi, 90)
    for f, d in main_d.items():
        st = stats(d)
        ax.hist(d["totalPhotons"], bins=bins, histtype="step", lw=2,
                color=COLOR[f], label=f"{LABEL[f]}: mean {st['mean']:.0f}, "
                                      f"median {st['median']:.0f}")
    ax.set_xlabel("detected photons (p.e.) per muon")
    ax.set_ylabel("muons")
    ax.set_title("Light collected by one 3x3 mm SiPM, 2 cm hexagonal tile",
                 loc="left", fontsize=12)
    ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "pe_per_muon.png"))

    # ---- 2. versus distance from the centre ------------------------------
    edges = np.array([0, 1.5, 3, 4.5, 6, 7.5, 10.0])
    mid = 0.5 * (edges[1:] + edges[:-1])
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    lines.append("\nmean p.e. versus distance of the muon from the centre (mm)")
    lines.append(f"{'r [mm]':<12}" + "".join(f"{f:>10}" for f in FINISH))
    radial = {}
    for f, d in main_d.items():
        r = np.hypot(d["impactX_mm"], d["impactY_mm"])
        m, e = [], []
        for a, b in zip(edges[:-1], edges[1:]):
            v = d["totalPhotons"][(r >= a) & (r < b)]
            m.append(v.mean())
            e.append(v.std(ddof=1) / np.sqrt(len(v)))
        radial[f] = m
        ax.errorbar(mid, m, yerr=e, marker="o", ms=7, lw=2, capsize=3,
                    color=COLOR[f], label=LABEL[f])
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        lines.append(f"{a:g}-{b:<9g}"
                     + "".join(f"{radial[f][i]:>10.1f}" for f in FINISH))
    ax.set_ylim(bottom=0)
    ax.set_xlabel("distance of muon from tile centre [mm]")
    ax.set_ylabel("mean p.e. per muon")
    ax.set_title("Uniformity across the tile", loc="left", fontsize=12)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "pe_vs_radius.png"))

    # ---- 3. maps -----------------------------------------------------------
    xe = np.arange(-10, 10.01, 1.0)
    ye = np.arange(-9, 9.01, 1.0)
    maps = {}
    for f, d in main_d.items():
        num, _, _ = np.histogram2d(d["impactX_mm"], d["impactY_mm"], (xe, ye),
                                   weights=d["totalPhotons"])
        den, _, _ = np.histogram2d(d["impactX_mm"], d["impactY_mm"], (xe, ye))
        maps[f] = np.where(den >= 5, num / np.maximum(den, 1), np.nan)
    vmax = np.nanpercentile(np.concatenate([m.ravel() for m in maps.values()]), 98)
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), constrained_layout=True)
    ang = np.linspace(0, 2 * np.pi, 7)
    for ax, f in zip(axes, FINISH):
        im = ax.pcolormesh(xe, ye, maps[f].T, cmap="Blues", vmin=0, vmax=vmax)
        ax.plot(HEX_SIDE * np.cos(ang), HEX_SIDE * np.sin(ang), color=INK2, lw=1)
        ax.add_patch(plt.Rectangle((-1.5, -1.5), 3, 3, fill=False, ec=INK, lw=1.2))
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_title(LABEL[f], loc="left", fontsize=12)
        ax.set_xlabel("muon x [mm]")
        ax.set_ylabel("muon y [mm]")
    fig.colorbar(im, ax=axes, extend="max",
                 label="mean p.e. per muon (square = SiPM)")
    fig.savefig(os.path.join(OUT, "pe_map.png"))

    # ---- 4. arrival times: all finishes, then one file per finish ----------
    # Panels 0-10 ns (100 ps bins) and 0-2 ns (10 ps bins); counts are the
    # number of detected photons per bin, summed over all muons of the case.
    ranges = ((10.0, 0.1), (2.0, 0.010))
    styles = {"paint": "-", "sheet": "--", "teflon": "-."}
    hist = {}
    for f, d in main_d.items():
        for r in ranges:
            bins = np.linspace(0, r[0], int(round(r[0] / r[1])) + 1)
            hist[(f, r)] = (bins, np.histogram(d["times"], bins)[0])
    ymax = {r: 1.08 * max(hist[(f, r)][1].max() for f in main_d) for r in ranges}

    def peak_time(f):
        """Maximum of the 0-10 ns histogram (100 ps bins), refined with a
        parabola through that bin and its two neighbours (about +-0.1 ns:
        the top of the curve is flat)."""
        bins, h = hist[(f, ranges[0])]
        k = int(np.clip(np.argmax(h), 1, len(h) - 2))
        y0, y1, y2 = h[k - 1], h[k], h[k + 1]
        den = y0 - 2 * y1 + y2
        shift = 0.5 * (y0 - y2) / den if den else 0.
        return 0.5 * (bins[k] + bins[k + 1]) + shift * (bins[1] - bins[0])

    def finish_axes(axes):
        for ax, (hi, width) in zip(axes, ranges):
            ax.set_xlabel("arrival time at the SiPM [ns]")
            ax.set_ylabel("number of detected photons")
            ax.set_title(f"0-{hi:g} ns, bins of {width*1000:g} ps", loc="left",
                         fontsize=12)
            ax.set_ylim(0, ymax[(hi, width)])

    lines.append("\narrival time of detected photons (muon starts at t = 0)")
    for f, d in main_d.items():
        q = np.percentile(d["times"], [10, 50, 90])
        lines.append(f"{f:<8} peak {peak_time(f):.2f} ns, 10%/50%/90% = "
                     f"{q[0]:.2f} / {q[1]:.2f} / {q[2]:.2f} ns, "
                     f"later than 12 ns: {100*(d['times'] > 12).mean():.1f}%")

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    for ax, r in zip(axes, ranges):
        for f in main_d:
            bins, h = hist[(f, r)]
            ax.stairs(h, bins, baseline=None, lw=1.8, color=COLOR[f],
                      ls=styles[f], label=LABEL[f])
    finish_axes(axes)
    axes[0].legend()
    fig.suptitle("Arrival time, all three edge finishes", x=0.01, ha="left",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "arrival_times_all.png"))
    plt.close(fig)

    for f, d in main_d.items():
        fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
        for ax, r in zip(axes, ranges):
            bins, h = hist[(f, r)]
            ax.stairs(h, bins, baseline=None, lw=2, color=COLOR[f],
                      label=LABEL[f])
        finish_axes(axes)
        fig.suptitle(f"{LABEL[f]}: {d['totalPhotons'].mean():.0f} p.e. per muon, "
                     f"peak arrival time {peak_time(f):.2f} ns", x=0.01,
                     ha="left", fontsize=12)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, f"arrival_times_{f}.png"))
        plt.close(fig)

    # ---- 5. does the conclusion depend on the assumptions? ----------------
    fig, ax = plt.subplots(figsize=(8.8, 0.7 * len(table) + 1.8))
    ypos = np.arange(len(table))[::-1]
    values = [1.0]
    for f, shift in zip(FINISH[1:], (0.13, -0.13)):
        pts = [(y + shift, ratio[f]) for y, (_, _, ratio) in zip(ypos, table)
               if f in ratio]
        values += [r for _, (r, _) in pts]
        ax.errorbar([r for _, (r, _) in pts], [y for y, _ in pts],
                    xerr=[e for _, (_, e) in pts], fmt="o", ms=8, capsize=3,
                    color=COLOR[f], label=f"{LABEL[f]} / paint")
        for y, (r, _) in pts:
            ax.annotate(f"{r:.2f}", (r, y), textcoords="offset points",
                        xytext=(11, -4), fontsize=9, color=INK2)
    ax.axvline(1.0, color=INK2, lw=1, ls="--")
    ax.set_yticks(ypos, [t for t, *_ in table])
    ax.set_ylim(-0.6, len(table) - 0.4)
    pad = 0.12 * (max(values) - min(values) + 0.1)
    ax.set_xlim(min(values) - pad, max(values) + pad)
    ax.set_xlabel("light collected relative to paint   (1 = same as paint)")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.4, 1.0), ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "ratio_to_paint.png"))

    text = "\n".join(lines)
    with open(os.path.join(OUT, "summary.txt"), "w") as fh:
        fh.write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
