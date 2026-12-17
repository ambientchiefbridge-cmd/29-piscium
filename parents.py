"""Explore spectral support for the putative slower parents, including aliases across season gaps."""

from shared import *
from scipy.signal import find_peaks


def finalists(t, g, w, Y, m, f0, half=0.004, N=5):
    h = np.c_[obs(g), design(t, m)]
    W = np.sqrt(w)[:, None]
    Q = np.linalg.qr(h * W)[0]
    Z = Y * W
    Z -= Q @ (Q.T @ Z)
    grid = np.arange(f0 - half, f0 + half + 1e-8, 0.00004)
    scores = np.zeros_like(grid)
    slope = scores.copy()
    for q in np.arange(-8, 9, 2) * 1.0e-8:
        a = 2 * np.pi * t[:, None] * grid + np.pi * q * t[:, None] ** 2
        a = np.stack([np.sin(a) * W, np.cos(a) * W], -1).reshape(len(t), -1)
        a -= Q @ (Q.T @ a)
        c = a[:, ::2]
        s = a[:, 1::2]
        c /= np.linalg.norm(c, axis=0)
        s -= (s * c).sum(0) * c
        s /= np.linalg.norm(s, axis=0)
        z = (((c.T @ Z) ** 2 + (s.T @ Z) ** 2).sum(1)) / (Z * Z).sum()
        slope[z > scores] = q
        scores = np.maximum(scores, z)
    idx = find_peaks(scores, distance=3)[0]
    return [(grid[j], slope[j], scores[j]) for j in idx[np.argsort(-scores[idx])[:N]]]


def run():
    d, t, g, x, lam, group = p.load()
    w = weight(d)
    z = p.prep(d, g, x[:, np.isin(group, ["core", "new"])]).mean(axis=1)
    out = []
    peaks = []
    single = []
    for width in [14, 0, 38]:
        a = (z - p.smooth(z, width, axis=1) if width else z)[:, p.USE]
        for name, j in [("La Silla", g < 2), ("before42", t < 2447.70)]:
            raw = p.prep(d[j], g[j], x[j][:, np.isin(group, ["core", "new"])]).mean(
                axis=1
            )
            y = p.winsor(
                (raw - p.smooth(raw, width, axis=1) if width else raw)[:, p.USE],
                d[j],
                g[j],
            )
            vals = (t[j], g[j], y, w[j])
            m, r = train(*vals, initial()[:2])
            priors = []
            for freq in [0.918, 1.065, 0.475]:
                hits = finalists(t[j], g[j], w[j], y, m, freq)
                priors.append(hits)
                for rank, (f, q, s) in enumerate(hits):
                    peaks.append(
                        dict(
                            width=width,
                            sample=name,
                            center=freq,
                            rank=rank + 1,
                            f=f,
                            q=q,
                            partial=s,
                        )
                    )
            for rule in ["base", "free", "sum", "with low1"]:
                cases = []
                if rule == "base":
                    cases = [(m, r)]
                elif rule == "with low1":
                    cases = [
                        train(*vals, np.vstack([m, h[:2]]), "free", span=10)
                        for h in priors[2]
                    ]
                elif rule == "free":
                    for c in priors[0]:
                        for b in priors[1]:
                            cases.append(
                                train(
                                    *vals, np.vstack([m, c[:2], b[:2]]), "free", span=10
                                )
                            )
                else:
                    # Include starts from either local maximum and the old neighborhood.
                    for u in (
                        [c[:2] for c in priors[0]]
                        + [m[0] - b[:2] for b in priors[1]]
                        + [[0.91808, 0]]
                    ):
                        cases.append(
                            train(*vals, np.vstack([m, u, m[0] - u]), "sum", span=10)
                        )
                sol, s = max(cases, key=lambda a: a[1])
                Y = a.copy()
                Y[j] = y
                test = condition(d, t, g, w, Y, j, sol)
                row = dict(
                    width=width,
                    sample=name,
                    model=rule,
                    starts=len(cases),
                    training=s,
                    test=test,
                )
                for i, label in enumerate("ABCD"):
                    row[label + "f"] = sol[i, 0] if i < len(sol) else ""
                    row[label + "q"] = sol[i, 1] if i < len(sol) else ""
                row["sumMinusA"] = (
                    sol[2, 0] + sol[3, 0] - sol[0, 0] if len(sol) == 4 else ""
                )
                out.append(row)
                if len(sol) == 4:
                    u = ~j
                    wt = w[u]
                    days = d[u]
                    co = fit_shapes(t[j], g[j], w[j], y, sol)
                    for index, key in enumerate("ABCD"):
                        K = np.c_[
                            obs(g[u]), design(t[u], np.delete(sol, index, axis=0))
                        ]
                        Z = remove(K, a[u], wt)
                        Q = remove(
                            K,
                            design(t[u], sol[index : index + 1])
                            @ co[2 * index : 2 * index + 2],
                            wt,
                        )
                        gain = p.perday(((2 * Z - Q) * Q).sum(1), days, wt)
                        den = p.perday((Z**2).sum(1), days, wt)
                        lo, hi = p.interval(gain, den, p.draws(len(den)))
                        single.append(
                            dict(
                                width=width,
                                sample=name,
                                model=rule,
                                wave=key,
                                rate=sol[index, 0],
                                n=len(den),
                                score=gain.sum() / den.sum(),
                                lo=lo,
                                hi=hi,
                            )
                        )
    save("marginal", single)
    save("parents", out)
    save("parent_peaks", peaks)


if __name__ == "__main__":
    run()
