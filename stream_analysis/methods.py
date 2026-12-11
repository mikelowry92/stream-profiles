"""Shared helpers and the three numerical methods used by the numbered steps.

Run this file on its own (`python methods.py`) to check the three methods against
synthetic channels whose steepness and concavity are known exactly.
"""
import json
import sys
import tomllib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def load_config():
    """Read config.toml (or the file named on the command line); return (config, output folder)."""
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "config.toml"
    cfg = tomllib.loads(path.read_text())
    out = HERE / cfg["output"]["dir"]
    out.mkdir(parents=True, exist_ok=True)
    return cfg, out


def log(out, text, new=False):
    """Print a line and append it to out/run_log.md, the record of what this run actually did."""
    print(text)
    with open(out / "run_log.md", "w" if new else "a") as f:
        f.write(text + "\n")


def stamp(out):
    """One-line provenance label printed under every figure."""
    p = json.loads((out / "provenance.json").read_text())
    return f"DEM {p['dem']['file']} sha256 {p['dem']['sha256'][:12]} | code {p['code_version'][:10]} | {p['run_started'][:10]}"


def savefig(fig, out, name):
    """Save a figure as PNG and PDF with the provenance label."""
    fig.get_layout_engine().set(rect=(0, 0.03, 1, 0.97))       # leaves a strip at the bottom for the label
    fig.text(0.995, 0.003, stamp(out), ha="right", va="bottom", fontsize=5, color="#666666")
    (out / "figures").mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out / "figures" / f"{name}.{ext}", dpi=200)


def linfit(x, y):
    """Ordinary least squares y = a + b x. Returns (b, a, r2)."""
    b, a = np.polyfit(x, y, 1)
    ss = ((y - y.mean()) ** 2).sum()
    return b, a, (1 - ((y - a - b * x) ** 2).sum() / ss) if ss > 0 else np.nan


def group_slope(g, x, y):
    """Least-squares slope of y on x within each group (g = 0..k-1). Returns (slope, r2, n) per group.

    With x = chi and y = elevation this is the chi-plot slope, i.e. ksn (Perron & Royden, 2013).
    """
    x, y = x - x.mean(), y - y.mean()          # centring keeps the sums well conditioned
    n = np.bincount(g).astype(float)
    sx, sy = np.bincount(g, x), np.bincount(g, y)
    sxx, syy, sxy = np.bincount(g, x * x) - sx**2 / n, np.bincount(g, y * y) - sy**2 / n, np.bincount(g, x * y) - sx * sy / n
    with np.errstate(divide="ignore", invalid="ignore"):
        return sxy / sxx, np.where(sxx * syy > 0, sxy**2 / (sxx * syy), np.nan), n


def slope_area(area_m2, drop_m, length_m, bin_width):
    """Concavity from a slope-area regression on log-binned data (Flint, 1974; Wobus et al., 2006).

    Channel links are grouped into drainage-area bins of equal width in log10(area). The gradient of a
    bin is its total elevation drop divided by its total channel length. log10(gradient) is regressed
    on mean log10(area); concavity is minus the slope. Returns (theta, ks, r2, number of bins used).
    """
    _, inv = np.unique(np.floor(np.log10(area_m2) / bin_width), return_inverse=True)
    grad = np.bincount(inv, drop_m) / np.bincount(inv, length_m)
    log_a = np.bincount(inv, np.log10(area_m2)) / np.bincount(inv)
    ok = grad > 0                                # a bin with no elevation drop has no log-gradient
    if ok.sum() < 3:
        return np.nan, np.nan, np.nan, int(ok.sum())
    b, a, r2 = linfit(log_a[ok], np.log10(grad[ok]))
    return -b, 10**a, r2, int(ok.sum())


def disorder(chi, z):
    """Chi-elevation disorder for each candidate concavity (Hergarten et al., 2016; Mudd et al., 2018).

    chi has one row per channel node and one column per candidate concavity. For each column the nodes
    are sorted by chi; disorder is (sum of |elevation steps| - elevation range) / elevation range. It is
    zero when every tributary plots on one monotonic chi-elevation curve; the best concavity minimises it.
    """
    order = np.argsort(chi, axis=0, kind="stable")
    span = np.ptp(z)
    return (np.abs(np.diff(z[order], axis=0)).sum(0) - span) / span if span > 0 else np.full(chi.shape[1], np.nan)


def theta_values(cfg):
    lo, hi, step = cfg["concavity"]["theta_grid"]
    return np.round(np.arange(lo, hi + step / 2, step), 6)


if __name__ == "__main__":
    # Self-check: two channels sharing an outlet, built with ksn = 50 and concavity = 0.5.
    KS, THETA, dx = 50.0, 0.5, 30.0
    thetas = np.round(np.arange(0.05, 1.0001, 0.025), 6)
    xs, areas = [], []
    for hack_c, length in ((2.0, 20000.0), (9.0, 8000.0)):        # area = 1 km2 + c * (distance from head)^1.8
        x = np.arange(0, length, dx)                               # distance from the outlet
        xs.append(x)
        areas.append(1e6 + hack_c * (length - x) ** 1.8)
    chi = [np.array([np.concatenate([[0], np.cumsum(0.5 * (a[1:] ** -t + a[:-1] ** -t) * dx)]) for t in thetas]).T for a in areas]
    k = int(np.argmin(np.abs(thetas - THETA)))
    z = [KS * c[:, k] for c in chi]

    ksn, r2, n = group_slope(np.repeat([0, 1], [len(xs[0]), len(xs[1])]), np.concatenate([c[:, k] for c in chi]), np.concatenate(z))
    assert np.allclose(ksn, KS) and np.allclose(r2, 1), ksn

    a, zz = areas[0], z[0]
    th, ks, r2, nb = slope_area(a[1:], zz[1:] - zz[:-1], np.full(len(a) - 1, dx), 0.1)
    assert abs(th - THETA) < 0.02 and abs(ks / KS - 1) < 0.2, (th, ks)

    d = disorder(np.vstack(chi), np.concatenate(z))
    assert thetas[np.argmin(d)] == THETA and d.min() < 1e-9, thetas[np.argmin(d)]
    print(f"methods self-check passed: ksn {ksn[0]:.2f} (true {KS}), slope-area theta {th:.3f}, chi theta {thetas[np.argmin(d)]} (true {THETA})")
