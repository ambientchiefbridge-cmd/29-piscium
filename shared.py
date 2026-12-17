"""Common inputs, output and numerics. Study 17 is a read-only dependency."""

import os, sys, csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT), str(ROOT / "study")]
import panels as p
from fit import train, initial
from panels import design, weight, reg, remove, obs, law

C = 299792.458


def save(tag, rows):
    path = Path(os.environ.get("RESULTS", ROOT / "results"))
    path.mkdir(exist_ok=True)
    with (path / (tag + ".csv")).open("w", encoding="utf8", newline="") as file:
        w = csv.DictWriter(file, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def finite(*arrays):
    if any(not np.isfinite(a).all() for a in arrays):
        raise ValueError("non-finite input")


def data(before=None):
    d, t, g, x, l, group = p.load()
    if before is not None:
        use = t < before
        d, t, g, x = d[use], t[use], g[use], x[use]
    finite(t, x)
    ids = np.array([r["keep"] == "1" for r in p.read("selection")])
    a = np.isin(group, ["core", "new"])
    z = p.prep(d, g, x[:, a]).mean(axis=1)
    y = (z - p.smooth(z, 14, axis=-1))[:, p.USE]
    return (
        d,
        t,
        g,
        weight(d),
        p.winsor(y, d, g),
        x[:, ids],
        np.array([int(r[:4]) for r in d]),
    )


def timing(t, g, w, Y, rule="free", seed=None):
    if seed is None:
        seed = initial()[:2]
    return train(t, g, Y, w, seed, rule, span=35)[0]


def relative(m):
    return m[:, 1] / m[:, 0]


def trial(H, y, w):
    return reg(H, y, w)


def score(y, z):
    finite(y, z)
    if np.sum(y * y) <= 1e-24:
        raise ValueError("no measurable residual variation")
    return 1 - ((y - z) ** 2).sum() / (y * y).sum()


def fit_shapes(t, g, w, Y, m):
    return reg(np.c_[obs(g), design(t, m)], Y, w)[-2 * len(m) :]


def condition(d, t, g, w, Y, j, m):
    # Per-instrument centering only. Do not refit the oscillating coefficients on the test dates.
    b = fit_shapes(t[j], g[j], w[j], Y[j], m)
    ix = ~j
    H = obs(g[ix])
    W = w[ix, None] ** 0.5
    return score(
        W * remove(H, Y[ix], w[ix]), W * remove(H, design(t[ix], m) @ b, w[ix])
    )
