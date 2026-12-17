"""Unseeded search over multiple cycle counts. Search nightly medians then refine on exposure times."""

from shared import *
from scipy.signal import find_peaks


def nights(d, t, g, Y):
    ids = np.array([day + "/" + str(k) for day, k in zip(d, g)])
    take = [ids == u for u in np.unique(ids)]
    return (
        np.array([d[i][0] for i in take]),
        np.array([np.median(t[i]) for i in take]),
        np.array([g[i][0] for i in take]),
        np.stack([np.median(Y[i], 0) for i in take]),
    )


def search(t, g, w, Y, prior=None, limit=14):
    # Weighted projection onto two quadratures after removing offsets and optional prior wave.
    finite(t, w, Y)
    H = obs(g)
    if prior is not None:
        H = np.c_[H, design(t, prior)]
    u = np.sqrt(w)[:, None]
    Q = np.linalg.qr(u * H)[0]
    Z = Y * u
    Z -= Q @ (Q.T @ Z)
    S = np.sum(Z**2)
    if S < 1e-24:
        raise ValueError("zero variation")
    grid = np.arange(0.1, 4.15000001, 4.0e-5)
    rates = np.arange(-10, 11, 2) * 1.0e-8
    best = np.zeros(len(grid))
    slope = best.copy()
    # Precompute sine and cosine of the linear term once and rotate each frequency by the chosen chirp.
    for i in range(0, len(grid), 1536):
        f = grid[i : i + 1536]
        phi = 2 * np.pi * t[:, None] * f
        a = u * np.sin(phi)
        b = u * np.cos(phi)
        for q in rates:
            k = np.pi * q * t[:, None] ** 2
            s = a * np.cos(k) + b * np.sin(k)
            c = b * np.cos(k) - a * np.sin(k)
            s -= Q @ (Q.T @ s)
            c -= Q @ (Q.T @ c)
            s /= np.maximum(1.0e-12, np.linalg.norm(s, axis=0))
            c -= (s * c).sum(0) * s
            c /= np.maximum(1.0e-12, np.linalg.norm(c, axis=0))
            frac = (((Z.T @ s) ** 2).sum(0) + ((Z.T @ c) ** 2).sum(0)) / S
            sl = slice(i, i + len(f))
            slope[sl] = np.where(frac > best[sl], q, slope[sl])
            best[sl] = np.maximum(frac, best[sl])
    ix = find_peaks(best, distance=3)[0]
    top = ix[np.argsort(-best[ix])[:limit]]
    return [(float(grid[i]), slope[i], best[i]) for i in top], len(grid) * len(rates)


def run():
    rows = []
    for sample, cut in [("full", None), ("before42", 2447.70)]:
        d, t, g, w, Y, x, yr = data(cut)
        keep = yr > 0
        days, T, G, A = nights(d[keep], t[keep], g[keep], Y[keep])
        W = weight(days)
        # One deterministic null sweep preserving a date's entire profile and the observed cadence.
        unique, index = np.unique(days, return_inverse=True)
        flip = np.random.default_rng(19581).choice([-1, 1], len(unique))[index, None]
        for label in ["real", "signed dates"]:
            if sample == "before42" and label != "real":
                continue
            y = A if label == "real" else remove(obs(G), A, W) * flip
            prior = None
            for step in [1, 2]:
                peaks, n = search(T, G, W, y, prior)
                result = []
                for rank, (f, q, power) in enumerate(peaks):
                    seed = (
                        np.array([[f, q]])
                        if prior is None
                        else np.vstack([prior, [f, q]])
                    )
                    if label == "real":
                        sol, r = train(t[keep], g[keep], Y[keep], w[keep], seed, span=8)
                    else:
                        sol, r = train(T, G, y, W, seed, span=8)
                    result.append((r, sol))
                    rows.append(
                        dict(
                            sample=sample,
                            control=label,
                            wave=step,
                            grid=n,
                            rank=rank + 1,
                            fgrid=f,
                            qgrid=q,
                            partial=power,
                            f=sol[-1, 0],
                            q=sol[-1, 1],
                            joint=r,
                        )
                    )
                prior = max(result, key=lambda a: a[0])[1]
                print(sample, label, step, prior, flush=True)
    save("broad", rows)


if __name__ == "__main__":
    run()
