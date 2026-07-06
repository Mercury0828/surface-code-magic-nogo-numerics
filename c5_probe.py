#!/usr/bin/env python3
"""
Self-avoiding-walk connective-constant probe for the conversion-polymer entropy scale.

Reproduces the spatial-strip proxy numbers in Appendix D of
"A conditional no-go for resource-free magic-axis measurement on a static surface code".

For each code distance d, this script deterministically enumerates all self-avoiding walks
(SAWs) up to length n_max on a width-(w=d) square-lattice strip, and estimates the connective
constant mu_perp(d) as the mean of the last three finite-length ratios c_{n+1}/c_n. The induced
proxy critical activity is z_c(d) = 1 / mu_perp(d).

This is a lower-dimensional proxy for the entropy scale of the accepted conversion-polymer gas;
it is not the operative spacetime connective constant. It shows that local positivity (per-cell
activity z <= 1) does not by itself put the accepted activity below z_c.

Pure Python standard library, deterministic (no randomness). Run: python3 c5_probe.py
"""

import sys
import math


def count_saws_on_strip(width, n_max):
    """Count self-avoiding walks of each length 0..n_max on a square-lattice strip of given width,
    rows in [0,width-1], columns unbounded (bounded in reach by n_max). Start at the middle of column 0.
    Returns list c[n] = number of SAWs of length n from the fixed start (growth constant = lim c_{n+1}/c_n)."""
    c = [0] * (n_max + 1)
    start = (width // 2, 0)
    visited = {start}                      # set of (row, col); col may go negative
    moves = ((1, 0), (-1, 0), (0, 1), (0, -1))

    def dfs(row, col, length):
        c[length] += 1
        if length == n_max:
            return
        for dr, dc in moves:
            nr, nc = row + dr, col + dc
            if nr < 0 or nr >= width:       # confined to the strip width
                continue
            if (nr, nc) in visited:          # self-avoiding
                continue
            visited.add((nr, nc))
            dfs(nr, nc, length + 1)
            visited.discard((nr, nc))

    sys.setrecursionlimit(10000)
    dfs(start[0], start[1], 0)
    return c


def mu_estimate(c):
    """Connective-constant estimate from the mean of the last three ratios c_{n+1}/c_n,
    plus the geometric-mean (c_n)^{1/n} as a cross-check."""
    ratios = [c[n + 1] / c[n] for n in range(1, len(c) - 1) if c[n] > 0]
    last_ratios = ratios[-3:] if len(ratios) >= 3 else ratios
    mu_ratio = sum(last_ratios) / len(last_ratios)
    n = len(c) - 1
    mu_geo = c[n] ** (1.0 / n) if c[n] > 0 else float("nan")
    return mu_ratio, mu_geo, ratios


# width w(d) for the rotated-surface-code annulus cross-section; use w = d (representative).
# n_max chosen per width to keep the enumeration to a few million SAWs on a laptop.
GRID = [(3, 3, 20), (5, 5, 18), (7, 7, 17), (9, 9, 16)]  # (d, width, n_max)


def main():
    print("SAW connective constant mu_perp(d) and proxy critical activity z_c=1/mu_perp on width-(w=d) strips")
    print("reference: square-lattice mu_SAW ~= 2.63816 (w->inf limit)\n")
    print(f"{'d':>3} {'w':>3} {'n_max':>5} {'mu_perp':>10} {'mu_geo':>8} {'z_c=1/mu':>9} {'tau(z=1)':>10}")
    results = []
    for d, w, nmax in GRID:
        c = count_saws_on_strip(w, nmax)
        mu_ratio, mu_geo, _ = mu_estimate(c)
        z_c = 1.0 / mu_ratio
        tau_at_z1 = -math.log(mu_ratio)     # line tension at the positivity worst case z=1 (<0 => supercritical)
        results.append((d, w, mu_ratio, mu_geo, z_c, tau_at_z1))
        print(f"{d:>3} {w:>3} {nmax:>5} {mu_ratio:>10.4f} {mu_geo:>8.4f} {z_c:>9.4f} {tau_at_z1:>10.4f}")

    print("\nReading:")
    print("- mu_perp(d) > 1 for all d  =>  z_c = 1/mu_perp < 1 strictly.  Subcriticality (mu*z<1) requires the")
    print("  accepted per-cell activity z_A < z_c < 1, which local positivity (z<=1) does NOT guarantee.")
    print("- At the positivity worst case z=1, tau = -log(mu_perp) < 0  =>  that ensemble is supercritical.")
    print("- z_c decreases with d (mu_perp increases toward 2.638)  =>  the constraint tightens for larger codes.")
    mono = all(results[i][4] >= results[i + 1][4] for i in range(len(results) - 1))
    print(f"\nz_c monotone non-increasing in d: {mono}")


if __name__ == "__main__":
    main()
