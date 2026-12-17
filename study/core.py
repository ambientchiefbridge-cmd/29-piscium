import numpy as np, csv
from scipy.ndimage import gaussian_filter1d as smooth
from scipy.optimize import minimize

from pathlib import Path

D = Path(__file__).resolve().parent
V = np.arange(-300.0, 301.0)
M = [0, 1, 2, 3, 4, 5]
A = 1.98330978
B = 2.03592118
SID = 1.00273791


def read(tag):
    with (D / (tag + ".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def save(tag, rr):
    with (D / (tag + ".csv")).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rr[0].keys())
        w.writeheader()
        w.writerows(rr)


def obs(g):
    return np.eye(1 + g.max())[g][:, np.unique(g)]


def weight(d):
    u, i, n = np.unique(d, return_inverse=True, return_counts=True)
    return 1 / n[i]


def design(t, terms):
    a = 2 * np.pi * np.array([t * f + 0.5 * t * t * q for f, q in terms]).T
    return np.stack((np.sin(a), np.cos(a)), axis=-1).reshape(len(t), -1)


def reg(H, Y, w):
    W = np.sqrt(w)[:, None]
    return np.linalg.lstsq(H * W, Y * W, rcond=None)[0]


def remove(H, Y, w):
    return Y - H @ reg(H, Y, w)


def solve(t, g, Y, w, terms):
    O = obs(g)
    H = np.c_[O, design(t, terms)]
    c = reg(H, Y, w)
    r = Y - H @ c
    return (
        c,
        r,
        1 - np.sum(w[:, None] * r * r) / np.sum(w[:, None] * remove(O, Y, w) ** 2),
    )
