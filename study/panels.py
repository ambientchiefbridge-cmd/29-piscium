"""Deterministic line selection, preprocessing and conditioning on the 16th study's timing laws."""

from core import np, read, save, D, smooth, weight, design, reg, obs, solve, remove

V = np.arange(-200.0, 201.0)
USE = (V >= -55) & (V <= 83) & ((V + 55) % 3 == 0)
BLUE = (V >= -159) & (V <= -84) & (V % 3 == 0)
RED = (V >= 111) & (V <= 186) & (V % 3 == 0)


def law(label="free"):
    q = next(
        r for r in read("validation") if r["model"] == label and r["width"] == "14"
    )
    return np.array(
        [[float(q[k + "f"]), float(q[k + "q"])] for k in "ABCD" if q[k + "f"]]
    )


def load():
    with np.load(D / "release.npz") as z:
        return tuple(
            z[k].astype(float) if k == "x" else z[k]
            for k in ["d", "t", "g", "x", "lam", "group"]
        )


def stabilize(y, inner=91, degree=1):
    # Divide by each spectrum's fitted smooth deviation from the instrument's median spectrum.
    v = (V - 14) / 100
    ix = (abs(v) > inner / 100) & (abs(v) < 1.83)
    H = np.stack([v**i for i in range(degree + 1)], axis=-1)
    med = np.median(y, axis=0)
    z = y / med[None]
    c = z[..., ix] @ np.linalg.pinv(H[ix]).T
    for _ in range(2):
        pred = c @ H.T
        diff = z - pred
        cap = 4 * 1.4826 * np.median(abs(diff[..., ix]), axis=-1, keepdims=True)
        c += np.clip(diff[..., ix], -cap, cap) @ np.linalg.pinv(H[ix]).T
    return y / (c @ H.T)


def prep(d, g, x, inner=91, degree=1):
    y = np.empty_like(x)
    for k in np.unique(g):
        i = g == k
        dt = d[i]
        z = stabilize(x[i], inner, degree)
        ref = np.median([np.median(z[dt == j], axis=0) for j in np.unique(dt)], axis=0)
        y[i] = z - ref[None]
    return y


def aggregate(a, how):
    if how == "median":
        return np.median(a, axis=1)
    if how == "mean":
        return np.mean(a, axis=1)
    return a.reshape(len(a), -1)


def winsor(y, d, g, clip=5):
    out = y.copy()
    for k in np.unique(g):
        i = g == k
        z = y[i]
        dt = d[i]
        u = np.stack([np.median(z[dt == j], axis=0) for j in np.unique(dt)])
        mid = np.median(u, 0)
        r = clip * 1.4826 * np.median(abs(u - mid), axis=0)
        out[i] = np.clip(z, mid - r, mid + r)
    return out


def center(z, w):
    return z - np.average(z, axis=0, weights=w)


def prep_subset(y, d, g, w):
    a = g < 2
    return winsor(y[a], d[a], g[a]), center(y[~a], w[~a])


def fit(Y, d, t, g, w, m):
    a = g < 2
    H = design(t, m)
    b = reg(np.c_[obs(g[a]), H[a]], Y, w[a])[-H.shape[1] :]
    test = center(H[~a], w[~a])
    return b, test @ b


def perday(x, d, w):
    return np.stack([(w[d == s] * x[d == s]).sum() for s in np.unique(d)])


def interval(delta, den, draws):
    return np.quantile((draws @ delta) / (draws @ den), [0.025, 0.975])


def draws(n, count=12000):
    return np.random.default_rng(112011).multinomial(n, np.ones(n) / n, size=count)


def score(Y, Z, d, t, g, w, spec, models):
    use = g == 2
    days = d[use]
    wt = w[use]
    dates = np.unique(days)

    def errors(pred):
        return perday(((Z - pred) ** 2).sum(1), days, wt)

    base = errors(0)
    bt = draws(len(base))
    row = spec.copy()
    r = []
    b, p = fit(Y, d, t, g, w, law()[:1])
    primary = errors(p)
    row["onlyA"] = 1 - primary.sum() / base.sum()
    losses = {}
    for label, m in models.items():
        b, p = fit(Y, d, t, g, w, m)
        ss = errors(p)
        losses[label] = ss
        row[label] = 1 - ss.sum() / base.sum()
    q = losses["free"]
    row["gainB"] = (primary - q).sum() / base.sum()
    row["BLo"], row["BHi"] = interval(primary - q, base, bt)
    row["vs8"] = (losses["fastB"] - q).sum() / base.sum()
    row["lo"], row["hi"] = interval(losses["fastB"] - q, base, bt)
    row["daysImproved"] = sum(q < primary)
    for j, date in enumerate(dates):
        r.append(
            dict(
                **spec,
                night=date,
                baseline=base[j],
                onlyA=primary[j],
                **{k: v[j] for k, v in losses.items()},
            )
        )
    return row, r


def run():
    d, t, g, x, lam, group = load()
    w = weight(d)
    a = g < 2
    z = prep(d, g, x)
    models = {
        k: law(v)
        for k, v in zip(
            ("free", "fastB", "slowB", "fastA", "slowA", "steady"),
            ("free", "alias 0 1", "alias 0 -1", "alias 1 0", "alias -1 0", "steady"),
        )
    }
    tab = []
    individual = []
    night = []
    for width in [14, 0, 38]:
        ar = z - smooth(z, width, axis=-1) if width else z
        for region, ix in [("line", USE), ("blue", BLUE), ("red", RED)]:
            if region != "line" and width != 14:
                continue
            v = ar[:, :, ix]
            for family in ("core", "new", "helium", "hydrogen", "other", "all metals"):
                choose = (
                    group == family
                    if family != "all metals"
                    else np.isin(group, ["core", "new"])
                )
                for how in ("mean", "median", "individual"):
                    field = aggregate(v[:, choose], how)
                    Y, Z = prep_subset(field, d, g, w)
                    ans, r = score(
                        Y,
                        Z,
                        d,
                        t,
                        g,
                        w,
                        dict(group=family, filter=width, region=region, method=how),
                        models,
                    )
                    tab.append(ans)
                    if region == "line" and how == "mean":
                        night.extend(r)
            if region == "line":
                for j, l in enumerate(lam):
                    Y, Z = prep_subset(v[:, j], d, g, w)
                    ans, r = score(
                        Y,
                        Z,
                        d,
                        t,
                        g,
                        w,
                        dict(group=group[j], line=l, filter=width),
                        models,
                    )
                    individual.append(ans)
    save("transfer", tab)
    save("line_tests", individual)
    save("site_dates", night)


if __name__ == "__main__":
    run()
