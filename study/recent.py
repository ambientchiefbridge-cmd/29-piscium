"""Test the suspected late phase change with two exposure settings and different instruments."""

from panels import *
from area import select


def estimate(P, Z, g, d):
    # Four scale factors adjust amplitude and phase of the two transferred patterns simultaneously.
    w = weight(d)
    G = obs(g)
    X = remove(G, P.reshape(len(P), -1), w).reshape(P.shape)
    Y = remove(G, Z, w)
    gram = np.einsum("nvk,nvl->nkl", X, X)
    rhs = np.einsum("nvk,nv->nk", X, Y)
    M = np.einsum("i,ijk->jk", w, gram)
    c = np.linalg.solve(M, w @ rhs)
    den = w @ (Y * Y).sum(1)

    def score(b):
        return 1 - (w @ ((Y - X @ b) ** 2).sum(1)) / den

    return c, score(np.array([1, 0, 1, 0])), score(c), np.linalg.cond(M)


def run():
    d, t, g, x, l, group = load()
    _, keep, _ = select(x, l, group)
    z = prep(d, g, x)
    train = d < "2024"
    with np.load(D / "short.npz") as ar:
        sdate, st, sz = ar["d"], ar["t"], ar["x"].astype(float)
    sg = np.full(len(st), 3)
    sz = prep(sdate, sg, sz)
    out = []
    point = []
    for family, sel in [
        ("core", group == "core"),
        ("new", group == "new"),
        ("isolated", keep),
    ]:
        for width in (14, 0):
            Y = z[:, sel].mean(1)
            days, tt, gg = d, t, g
            if family == "core":
                Y = np.r_[Y, sz.mean(1)]
                days, tt, gg = np.r_[d, sdate], np.r_[t, st], np.r_[g, sg]
            Y = (Y - smooth(Y, width, axis=-1) if width else Y)[:, USE]
            for tag in ["free", "alias 0 1"]:
                H = design(tt, law(tag))
                ii = (days < "2024") & (gg < 3)
                b = reg(
                    np.c_[obs(gg[ii]), H[ii]],
                    winsor(Y[ii], days[ii], gg[ii]),
                    weight(days[ii]),
                )[-4:]
                P = np.stack(
                    [
                        a
                        for i in [0, 2]
                        for a in (
                            H[:, i : i + 2] @ b[i : i + 2],
                            H[:, i : i + 2] @ np.stack([-b[i + 1], b[i]]),
                        )
                    ],
                    axis=2,
                )
                for source, select_site in [
                    ("original", gg < 3),
                    ("HARPS", gg == 0),
                    ("71 sec", gg == 2),
                    ("18 sec", gg == 3),
                    ("matched 71", (gg == 2) & np.isin(days, sdate)),
                    ("both settings", gg >= 2),
                ]:
                    if (
                        source in ["18 sec", "both settings", "matched 71"]
                        and family != "core"
                    ):
                        continue
                    for start, end in [
                        ("2024", "2027"),
                        ("2024", "2025"),
                        ("2025", "2026"),
                        ("2026", "2027"),
                    ]:
                        j = (days >= start) & (days < end) & select_site
                        dates = np.unique(days[j])
                        if len(dates) < 4:
                            continue
                        c, base, fit, cond = estimate(P[j], Y[j], gg[j], days[j])
                        val = c[::2] + 1j * c[1::2]
                        tab = dict(
                            group=family,
                            width=width,
                            timing=tag,
                            instrument=source,
                            first=start,
                            last=int(end) - 1,
                            dates=len(dates),
                            condition=cond,
                            fixedScore=base,
                            adjustedScore=fit,
                        )
                        vals = []
                        for day in dates:
                            u = j & (days != day)
                            v = estimate(P[u], Y[u], gg[u], days[u])[0]
                            vals.append(v[::2] + 1j * v[1::2])
                        for k, key in enumerate("AB"):
                            a = np.angle(val[k]) / (2 * np.pi)
                            v = a + np.angle(np.array(vals)[:, k] / val[k]) / (
                                2 * np.pi
                            )
                            tab[key + "phase"] = a
                            tab[key + "low"] = min(v)
                            tab[key + "high"] = max(v)
                            tab[key + "amp"] = abs(val[k])
                        out.append(tab)
    save("recent", out)


if __name__ == "__main__":
    run()
