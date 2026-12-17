"""Common Doppler hypothesis versus robust, relative line centers matched within instrument."""

from shared import *
from scipy.optimize import minimize


def joint(t, g, w, Y, kind="common", start=None):
    # q_i = f_i k for a source in uniform radial acceleration. Two components of a binary have opposite k.
    if start is None:
        start = initial()[:2]
    f0 = start[:, 0].copy()
    if kind == "free":
        return timing(t, g, w, Y, "free", start)
    if kind == "steady":
        return timing(t, g, w, Y, "steady", start)

    def curve(x):
        f = f0 + x[:2] * 1.0e-5
        if kind == "common":
            k = np.array([x[2], x[2]])
        elif kind == "opposite":
            k = np.array([x[2], x[2] * -np.exp(x[3])])
        else:
            k = np.repeat(float(kind) / 1.0e-8, 2)
        return np.c_[f, f * k * 1.0e-8]

    def loss(x):
        m = curve(x)
        H = np.c_[obs(g), design(t, m)]
        return np.sum(w[:, None] * remove(H, Y, w) ** 2) / base

    base = np.sum(w[:, None] * remove(obs(g), Y, w) ** 2)
    x = [0.0, 0.0]
    bounds = [(-40, 40)] * 2
    if kind in ("common", "opposite"):
        x.append(1.65)
        bounds.append((-6, 6))
    if kind == "opposite":
        x.append(0.0)
        bounds.append((-np.log(4.0), np.log(4.0)))
    starts = [x]
    if kind == "opposite":
        starts = [[0, 0, 1.5, -1], [0, 0, -0.6, 1], [0, 0, 0.5, 0]]
    best = min(
        (
            minimize(
                loss,
                s,
                method="L-BFGS-B",
                bounds=bounds,
                options=dict(ftol=1.0e-12, gtol=1.0e-7),
            )
            for s in starts
        ),
        key=lambda r: r.fun,
    )
    return curve(best.x)


def slope(t, y, g, w):
    x = (t - np.average(t, weights=w)) / 365.25
    return float(reg(np.c_[obs(g), x], y[:, None], w)[-1, 0])


def bootstrap(t, y, g, w, years):
    yrs, idx = np.unique(years, return_inverse=True)
    weights = p.draws(len(yrs), 2000)[:, idx] * w
    a = []
    for sample in weights:
        if np.ptp(t[sample > 0]) > 365.25:
            a.append(slope(t, y, g, sample))
    return np.percentile(a, [2.5, 97.5])


def velocities(x, t, d, g, acc):
    # Continuum and slope projected out separately for each line. Use the peak near the center, with sub-pixel interpolation.
    finite(x, t, acc)
    v = p.V
    sel = (v >= -63) & (v <= 91)
    bins = np.arange(-85, 86)
    Q = np.linalg.qr(np.c_[np.ones(sel.sum()), v[sel]])[0]

    def norm(y):
        b = y - (y @ Q) @ Q.T
        den = np.linalg.norm(b, axis=-1, keepdims=True)
        if np.min(den) < 1e-10:
            raise ValueError("flat profile")
        return b / den

    def match(raw, bank):
        y = norm(raw[:, :, sel])
        sims = np.einsum("ijk,ljk->ijl", y, bank, optimize=True)
        idx = sims.argmax(-1)
        edge = (idx == 0) | (idx == len(bins) - 1)
        if np.any(edge.sum(1) > 3):
            raise ValueError("too many edge matches")
        idx = np.clip(idx, 1, len(bins) - 2)
        a, b, c = [
            np.take_along_axis(sims, (idx + j)[..., None], 2)[..., 0]
            for j in [-1, 0, 1]
        ]
        return np.where(edge, np.nan, bins[idx]) + 0.5 * (a - c) / (a - 2 * b + c)

    measured = np.zeros((len(x), x.shape[1]))
    mock = measured.copy()
    flat = measured.copy()
    for k in np.unique(g):
        ix = g == k
        dates = d[ix]
        h = x[ix]
        ref = np.median(
            [np.median(h[dates == a], axis=0) for a in np.unique(dates)], axis=0
        )
        bank = norm(np.stack([np.roll(ref, j, axis=1)[:, sel] for j in bins]))
        measured[ix] = match(h, bank)
        dv = acc * (t[ix] - 0.5 * (t[ix].min() + t[ix].max())) / 365.25

        # Translate the real, variable profiles, including blends and measurement noise.
        def inject(arr, shift):
            return np.stack(
                [
                    np.stack([np.interp(v - u, v, line) for line in r])
                    for u, r in zip(shift, arr)
                ]
            )

        mock[ix] = match(inject(h, dv), bank)
        flat[ix] = match(inject([ref] * len(dv), dv), bank)
    return [np.nanmedian(y, axis=1) for y in (measured, mock, flat)], measured


def run():
    d, t, g, w, Y, x, yr = data()
    common = joint(t, g, w, Y)
    acc = -C * 365.25 * relative(common)[0]
    (rv, shifted, synthetic), line = velocities(x, t, d, g, acc)
    out = []
    fit = []
    dates = []
    fold = []
    for name, k in [
        ("all", g >= 0),
        ("HARPS", g == 0),
        ("FEROS", g == 1),
        ("ESPRESSO", g == 2),
        ("La Silla", g < 2),
        ("pre-TESS", t < 2447.70),
        ("through 2023", yr <= 2023),
    ]:
        a = t[k]
        y = rv[k]
        G = g[k]
        W = weight(d[k])
        X = Y[k]
        beta = slope(a, y, G, W)
        bounds = bootstrap(a, y, G, W, yr[k])
        # Fit shifts with oscillation terms and, separately, unconstrained yearly observing-season signal.
        seasonal = np.c_[np.sin(a * 2 * np.pi / 365.25), np.cos(a * 2 * np.pi / 365.25)]
        V = np.c_[obs(G), design(a, common), seasonal, (a - a.mean()) / 365.25]
        cond = reg(V, y[:, None], W)[-1, 0]
        sl = [
            slope(
                a[np.isfinite(h)],
                h[np.isfinite(h)],
                G[np.isfinite(h)],
                W[np.isfinite(h)],
            )
            for h in line[k].T
        ]
        out.append(
            dict(
                sample=name,
                edgeCount=(~np.isfinite(line[k])).sum(),
                nights=len(np.unique(d[k])),
                years=np.ptp(a) / 365.25,
                slope=beta,
                lo=bounds[0],
                hi=bounds[1],
                adjusted=cond,
                minLine=min(sl),
                maxLine=max(sl),
                required=acc,
                requiredSpan=abs(acc) * np.ptp(a) / 365.25,
                actualSpan=np.ptp(remove(obs(G), y[:, None], W)),
                added=slope(a, shifted[k], G, W) - beta,
                staticInjection=slope(a, synthetic[k], G, W),
            )
        )
        for kind in ["free", "common", "steady", "opposite", "measured RV"]:
            m = joint(a, G, W, X, kind if kind != "measured RV" else -beta / C / 365.25)
            R = remove(np.c_[obs(G), design(a, m)], X, W)
            fit.append(
                dict(
                    sample=name,
                    model=kind,
                    fit=1
                    - np.sum(W[:, None] * R**2)
                    / np.sum(W[:, None] * remove(obs(G), X, W) ** 2),
                    Af=m[0, 0],
                    Bf=m[1, 0],
                    Aq=m[0, 1],
                    Bq=m[1, 1],
                    accA=-C * 365.25 * relative(m)[0],
                    accB=-C * 365.25 * relative(m)[1],
                )
            )
    for date in sorted(set(d)):
        for k in np.unique(g[d == date]):
            ix = (d == date) & (g == k)
            dates.append(
                dict(
                    night=date,
                    instrument=["HARPS", "FEROS", "ESPRESSO"][k],
                    btjd=t[ix].mean(),
                    rv=rv[ix].mean(),
                    injected=shifted[ix].mean(),
                    mock=synthetic[ix].mean(),
                )
            )
    for first, last in [
        (2004, 2008),
        (2009, 2012),
        (2013, 2016),
        (2017, 2020),
        (2021, 2023),
        (2024, 2026),
    ]:
        j = (yr < first) | (yr > last)
        for kind in ["free", "common", "steady", "opposite", "measured RV"]:
            beta = slope(t[j], rv[j], g[j], w[j])
            m = joint(
                t[j],
                g[j],
                w[j],
                Y[j],
                kind if kind != "measured RV" else -beta / C / 365.25,
            )
            fold.append(
                dict(
                    first=first,
                    last=last,
                    model=kind,
                    n=len(np.unique(d[~j])),
                    score=condition(d, t, g, w, Y, j, m),
                )
            )
    save("velocity", out)
    save("motion", fit)
    save("velocities", dates)
    save("motion_eras", fold)


if __name__ == "__main__":
    run()
