#!/usr/bin/env python3
"""
Rank candidate positions for a PAIR of SiPMs from the photon arrival map.

Reads sipm_bar.root written by a /sipm/map/enable run and, for every pair of
non-overlapping sensor footprints on the tile face, sums the photons that
arrived inside the coincidence window. Prints the best pairs and writes the
maps to PNG.

    python3 pair_scan.py sipm_bar.root

The sensor footprint defaults to the 4.2 x 3.0 mm part already in the
geometry. Since the map is binned at 3 mm, a footprint is approximated by
the set of bins its rectangle overlaps -- so keep the map bin size at or
below the sensor's short side or the quantisation will dominate.
"""

import sys
import itertools
import numpy as np
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HEX_SIDE = 15.0        # mm, vertex-to-vertex half-width (x)
HEX_APOTHEM = HEX_SIDE * np.sqrt(3.0) / 2.0   # mm, flat-to-flat half-height (y)

SENSOR_X = 4.2         # mm
SENSOR_Y = 3.0         # mm


def inside_hex(x, y, apothem=HEX_APOTHEM):
    """Same test the generator and detector use, so the mask agrees."""
    return (np.abs(y) <= apothem) & (
        np.abs(x) * np.sqrt(3.0) / 2.0 + np.abs(y) / 2.0 <= apothem
    )


def load_maps(path, tile=0):
    f = uproot.open(path)

    h_all = f[f"mapAll_tile{tile}"]
    h_win = f[f"mapWin_tile{tile}"]

    # uproot gives (values, xedges, yedges); H2 values are (nx, ny) here,
    # transposed to (ny, nx) so row index is y -- matching the C++ bin
    # layout bin = iy * nBinsX + ix.
    vals_all = h_all.values().T
    vals_win = h_win.values().T
    xedges = h_all.axis(0).edges()
    yedges = h_all.axis(1).edges()

    return vals_all, vals_win, xedges, yedges


def footprint_masks(xedges, yedges, sensor_x=SENSOR_X, sensor_y=SENSOR_Y):
    """
    One boolean mask per candidate sensor position.

    Candidates are centred on every bin centre whose footprint stays inside
    the hexagon. Returns (masks, centres) with masks shaped (ny, nx).
    """
    xc = 0.5 * (xedges[:-1] + xedges[1:])
    yc = 0.5 * (yedges[:-1] + yedges[1:])
    XC, YC = np.meshgrid(xc, yc)          # (ny, nx)

    masks, centres = [], []
    hx, hy = sensor_x / 2.0, sensor_y / 2.0

    for iy, cy in enumerate(yc):
        for ix, cx in enumerate(xc):
            # Require all four corners of the sensor inside the hexagon,
            # so a "best" position is never one hanging off the edge.
            corners = [(cx - hx, cy - hy), (cx + hx, cy - hy),
                       (cx - hx, cy + hy), (cx + hx, cy + hy)]
            if not all(inside_hex(px, py) for px, py in corners):
                continue

            m = (np.abs(XC - cx) < (hx + 0.5 * (xedges[1] - xedges[0]))) & \
                (np.abs(YC - cy) < (hy + 0.5 * (yedges[1] - yedges[0])))
            if not m.any():
                continue
            masks.append(m)
            centres.append((cx, cy))

    return masks, centres


def scan_pairs(counts, masks, centres, min_separation=6.0, top=15):
    """Sum counts under every disjoint pair of footprints, best first."""
    singles = np.array([counts[m].sum() for m in masks])

    results = []
    for i, j in itertools.combinations(range(len(masks)), 2):
        (xi, yi), (xj, yj) = centres[i], centres[j]
        if np.hypot(xi - xj, yi - yj) < min_separation:
            continue
        if (masks[i] & masks[j]).any():      # physically overlapping sensors
            continue
        results.append((singles[i] + singles[j], centres[i], centres[j],
                        singles[i], singles[j]))

    results.sort(key=lambda r: -r[0])
    return singles, results[:top]


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "sipm_bar.root"
    tile = int(sys.argv[2]) if len(sys.argv) > 2 else 0

    vals_all, vals_win, xe, ye = load_maps(path, tile)
    masks, centres = footprint_masks(xe, ye)

    if not masks:
        sys.exit("No sensor footprint fits inside the hexagon. "
                 "Check the bin size against the sensor dimensions.")

    print(f"tile {tile}: {len(masks)} candidate positions, "
          f"{vals_all.sum():.0f} arrivals total, "
          f"{vals_win.sum():.0f} within the window\n")

    singles, best = scan_pairs(vals_win, masks, centres)

    print("Best SiPM pairs by in-window photon yield")
    print(f"{'rank':>4}  {'total':>10}  {'sensor A (mm)':>18}  "
          f"{'sensor B (mm)':>18}  {'balance':>8}")
    for rank, (tot, a, b, sa, sb) in enumerate(best, 1):
        bal = min(sa, sb) / max(sa, sb) if max(sa, sb) > 0 else 0.0
        print(f"{rank:>4}  {tot:>10.0f}  ({a[0]:6.2f},{a[1]:6.2f})     "
              f"({b[0]:6.2f},{b[1]:6.2f})     {bal:>7.3f}")

    print("\n'balance' is the ratio of the weaker sensor to the stronger "
          "one. A balanced pair usually gives better timing than a slightly "
          "brighter lopsided one, so do not read rank 1 as the answer "
          "without looking at this column.")

    # ---- plots ----------------------------------------------------------
    extent = [xe[0], xe[-1], ye[0], ye[-1]]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, data, title in (
        (axes[0], vals_all, "All arrivals"),
        (axes[1], vals_win, "Within time window"),
    ):
        im = ax.imshow(data, origin="lower", extent=extent, aspect="equal")
        fig.colorbar(im, ax=ax, label="photons")
        ax.set_xlabel("x [mm]")
        ax.set_ylabel("y [mm]")
        ax.set_title(f"{title} — tile {tile}")

        # hexagon outline, for orientation
        ang = np.deg2rad(np.arange(0, 361, 60))
        ax.plot(HEX_SIDE * np.cos(ang), HEX_SIDE * np.sin(ang),
                color="white", lw=1.2)

    if best:
        for (cx, cy) in (best[0][1], best[0][2]):
            axes[1].add_patch(plt.Rectangle(
                (cx - SENSOR_X / 2, cy - SENSOR_Y / 2), SENSOR_X, SENSOR_Y,
                fill=False, edgecolor="red", lw=2))

    fig.tight_layout()
    out = f"photon_map_tile{tile}.png"
    fig.savefig(out, dpi=150)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
