"""How often do the waves agree in phase across independent eras and individual line groups?"""

from shear import *
from fit import train, initial


def run():
    d, t, g, w, trainmask, y, params = inputs()
    a = np.array([int(dt[:4]) for dt in d])
    bins = [
        (2004, 2008),
        (2009, 2012),
        (2013, 2016),
        (2017, 2020),
        (2021, 2023),
        (2024, 2026),
    ]
    rows = []
    dates = []
    timing = []
    _, _, _, x, l, group = load()
    new = prep(d, g, x[:, group == "new"]).mean(1)
    for name, Y in [("isolated", y), ("new", new)]:
        Y = (Y - smooth(Y, 14, axis=-1))[:, USE]
        for i, j in bins:
            test = (a >= i) & (a <= j)
            tr = ~test
            xx = winsor(Y[tr], d[tr], g[tr])
            zz = Y[test]
            # Local timings from other years. Also compare the full-data law and the +1 alias at fixed timing.
            for model in ("fixed", "omitted", "fast B"):
                m = law("alias 0 1" if model == "fast B" else "free")
                if model == "omitted":
                    m, _ = train(t[tr], g[tr], xx, w[tr], initial()[:2])
                q = design(t, m)
                b = reg(np.c_[obs(g[tr]), q[tr]], xx, w[tr])[-4:]
                for k in [0, 1]:
                    # Allow arbitrary instrumental offsets and arbitrary amplitude and phase for the other wave in this era.
                    h = np.c_[obs(g[test]), q[test, 2 - 2 * k : 4 - 2 * k]]
                    W = w[test]
                    days = d[test]
                    U = remove(h, q[test, 2 * k : 2 * k + 2], W)
                    z = remove(h, zz, W)
                    c = b[2 * k : 2 * k + 2]
                    pred = U @ c
                    rotation = U @ np.stack([-c[1], c[0]])
                    P = np.stack([pred, rotation], 2)
                    P = P.reshape(-1, 2)
                    wt = np.repeat(W, z.shape[1])
                    beta = reg(P, z.ravel()[:, None], wt)[:, 0]
                    den = perday((z * z).sum(1), days, W)
                    improve = perday(((2 * z - pred) * pred).sum(1), days, W)
                    lo, hi = interval(improve, den, draws(len(den)))
                    rows.append(
                        dict(
                            group=name,
                            model=model,
                            first=i,
                            last=j,
                            n=len(den),
                            term="AB"[k],
                            scale=np.linalg.norm(beta),
                            phase=np.arctan2(beta[1], beta[0]) / (2 * np.pi),
                            aligned=beta[0],
                            gain=improve.sum() / den.sum(),
                            lower=lo,
                            upper=hi,
                            better=sum(improve > 0),
                        )
                    )
                    if model == "omitted" and name == "isolated":
                        for u, v, dt in zip(improve, den, np.unique(days)):
                            dates.append(
                                dict(night=dt, term="AB"[k], gain=u, baseline=v)
                            )
    # Conditional bootstrap resampling whole years across different sets of lines.
    for tag, Y in [
        ("new", new),
        ("isolated", y),
        ("metals", prep(d, g, x[:, np.isin(group, ["new", "core"])]).mean(1)),
    ]:
        for filt in [14, 0]:
            X = winsor((Y - smooth(Y, filt, axis=-1) if filt else Y)[:, USE], d, g)
            m, p = train(t, g, X, w, initial()[:2])
            yrs, id = np.unique(a, return_inverse=True)
            sims = np.array(
                [train(t, g, X, w * r[id], m, span=6)[0] for r in draws(len(yrs), 700)]
            )
            for k, u in enumerate("AB"):
                for key, fn in [
                    ("reference", lambda z: 86400 / z[..., 0]),
                    ("last", lambda z: 86400 / (z[..., 0] + t.max() * z[..., 1])),
                    ("slope", lambda z: -86400 * 365.25 * z[..., 1] / z[..., 0] ** 2),
                ]:
                    z = fn(sims[:, k, :])
                    timing.append(
                        dict(
                            group=tag,
                            width=filt,
                            term=u,
                            param=key,
                            value=fn(m[k]),
                            lo=np.quantile(z, 0.025),
                            hi=np.quantile(z, 0.975),
                        )
                    )
    save("eras", rows)
    save("era_dates", dates)
    save("ranges", timing)


if __name__ == "__main__":
    run()
