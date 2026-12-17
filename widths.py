"""Can two accelerating components hide by keeping their combined centroid nearly fixed?"""

from shared import *
from acceleration import joint


def moment(y, radius):
    # Fit a straight continuum independently to both wings together. Integrate signed absorption.
    v = p.V - 14.0
    wing = (abs(v) >= 113) & (abs(v) <= 165)
    X = np.c_[np.ones(len(v)), v]
    cont = (X @ np.linalg.lstsq(X[wing], y[:, wing].T, rcond=None)[0]).T
    i = abs(v) <= radius
    a = (cont - y)[:, i]
    den = a.sum(1)
    if np.min(den) <= 0:
        raise ValueError("nonpositive area")
    mu = (a @ v[i]) / den
    return (a @ (v[i] ** 2)) / den - mu**2


def blend(y, z, alpha):
    # z is the signed separation. Keep the centroid fixed by construction.
    rows = []
    for line, delta in zip(y, z):
        left = np.interp(p.V - (1 - alpha) * delta, p.V, line)
        right = np.interp(p.V + alpha * delta, p.V, line)
        rows.append(alpha * left + (1 - alpha) * right)
    return np.stack(rows)


def estimate(T, g, w, y, years):
    # Common curvature with separate instrument offsets and linear slopes.
    O = obs(g)
    H = np.c_[O, O * T[:, None], T**2]
    b = reg(H, y, w)[-1]
    u, j = np.unique(years, return_inverse=True)
    draws = p.draws(len(u), 2000)
    sims = []
    for a in draws:
        wt = w * a[j]
        if np.ptp(T[wt > 0]) < 10:
            continue
        sims.append(reg(H, y, wt)[-1, 0])
    return b, np.percentile(sims, [2.5, 97.5]), len(sims)


def run():
    d, t, g, w, Y, x, yr = data()
    law = joint(t, g, w, Y, "opposite")
    dv = np.ptp(-C * 365.25 * relative(law))
    T = (t - 0.5 * (t.min() + t.max())) / 365.25
    out = []
    raw = x.mean(axis=1)
    for alpha in [0.25, 0.5, 0.75]:
        # Total change ~51 km/s. Midpoint and alternative crossover epochs are illustrative.
        for offset in [0.0, -12.0, 12.0]:
            z = dv * T + offset
            artificial = blend(raw, z, alpha)
            for window in [80, 95, 105]:
                pair = np.stack([moment(y, window) for y in [raw, artificial]], axis=1)
                for name, k in [("all", g >= 0), ("HARPS", g == 0), ("FEROS", g == 1)]:
                    b, ci, n = estimate(T[k], g[k], weight(d[k]), pair[k], yr[k])
                    out.append(
                        dict(
                            sample=name,
                            radius=window,
                            lightA=alpha,
                            centerOffset=offset,
                            relativeSlope=dv,
                            required=alpha * (1 - alpha) * dv**2,
                            measured=b[0],
                            lo=ci[0],
                            hi=ci[1],
                            added=b[1] - b[0],
                            resamples=n,
                        )
                    )
    save("widths", out)


if __name__ == "__main__":
    run()
