"""Separate timing fits, and consequences at uncommon sidereal phases."""

from panels import *
from fit import train, initial


def terms_table(label, m):
    return {
        label + "f": m[0],
        label + "q": m[1],
        label + "ref": 86400 / m[0],
        label + "last": 86400 / (m[0] + 4382.524764650501 * m[1]),
        label + "sYr": -86400 * 365.25 * m[1] / m[0] ** 2,
    }


def run():
    d, t, g, x, lam, group = load()
    z = prep(d, g, x)
    w = weight(d)
    tab = []
    cross = []
    phase = []
    series = []
    u, ind = np.unique(d, return_inverse=True)
    # Define the center of the sidereal phase distribution on the circle, then hold entire nights out.
    sid = 1.00273791
    ph = (
        np.angle(
            np.exp(2j * np.pi * t * sid)
            / np.average(np.exp(2j * np.pi * t * sid), weights=w)
        )
        / (2 * np.pi)
        * 24
    )
    hours = np.bincount(ind, weights=ph * w)
    for filt in [14, 38, 0]:
        y = (z - smooth(z, filt, axis=-1) if filt else z)[:, :, USE]
        for family in ("core", "new", "helium", "hydrogen", "all metals"):
            mask = (
                group == family
                if family != "all metals"
                else np.isin(group, ["core", "new"])
            )
            X = y[:, mask].mean(axis=1)
            Y = winsor(X, d, g)
            for site, j in [
                ("all", g >= 0),
                ("La Silla", g < 2),
                ("Paranal", g == 2),
                ("HARPS", g == 0),
                ("FEROS", g == 1),
            ]:
                H = np.c_[obs(g[j]), design(t[j], law())]
                b = reg(H, Y[j], weight(d[j]))[-4:]
                c = b[::2] + 1j * b[1::2]
                if family == "core":
                    if site == "all":
                        refs = {}
                    refs[site] = c
                for k, name in enumerate("AB"):
                    ref = refs[site][k]
                    zz = c[k]
                    ratio = ref.conj() @ zz / np.linalg.norm(ref) ** 2
                    phase.append(
                        dict(
                            filter=filt,
                            group=family,
                            site=site,
                            term=name,
                            ratio=abs(ratio),
                            offset=np.angle(ratio) / (2 * np.pi),
                            similarity=abs(ref.conj() @ zz)
                            / np.linalg.norm(ref)
                            / np.linalg.norm(zz),
                        )
                    )
                if site == "Paranal":
                    continue
                for i in [0, 1, -1]:
                    s = initial(0, i)[:2]
                    m, p = train(t[j], g[j], Y[j], weight(d[j]), s)
                    tab.append(
                        dict(
                            group=family,
                            filter=filt,
                            site=site,
                            alias=i,
                            power=p,
                            **terms_table("A", m[0]),
                            **terms_table("B", m[1]),
                        )
                    )
            if family in ("helium", "hydrogen"):
                continue
            for fraction in [0.2, 0.35, 0.5]:
                tail = abs(hours) >= np.quantile(abs(hours), 1 - fraction)
                test = tail[ind]
                tr = ~test
                Xtr = winsor(X[tr], d[tr], g[tr])
                for nuisance in ["offsets", "offsets + A", "offsets + A + slow"]:
                    base = obs(g[test])
                    if nuisance != "offsets":
                        base = np.c_[base, design(t[test], law()[:1])]
                    if "slow" in nuisance:
                        base = np.c_[base, design(t[test], law("four both")[2:])]
                    wt = w[test]
                    Z = remove(base, X[test], wt)
                    errs = {}
                    for key, id in [
                        ("A only", None),
                        ("standard", 0),
                        ("faster", 1),
                        ("slower", -1),
                    ]:
                        terms, _ = train(
                            t[tr],
                            g[tr],
                            Xtr,
                            w[tr],
                            initial(0, id or 0)[: 1 if id == None else 2],
                        )
                        co = reg(np.c_[obs(g[tr]), design(t[tr], terms)], Xtr, w[tr])[
                            -len(terms) * 2 :
                        ]
                        Zp = remove(base, design(t[test], terms) @ co, wt)
                        errs[key] = perday(((Z - Zp) ** 2).sum(1), d[test], wt)
                    den = perday((Z**2).sum(1), d[test], wt)
                    diff = errs["faster"] - errs["standard"]
                    lo, hi = interval(diff, den, draws(len(den)))
                    cross.append(
                        dict(
                            group=family,
                            filter=filt,
                            fraction=fraction,
                            nuisance=nuisance,
                            hours=min(abs(hours[tail])),
                            dates=sum(tail),
                            **{k: 1 - a.sum() / den.sum() for k, a in errs.items()},
                            vsFast=diff.sum() / den.sum(),
                            lo=lo,
                            hi=hi,
                        )
                    )
                    if fraction == 0.35 and nuisance == "offsets + A" and filt == 14:
                        for i, a in enumerate(u[tail]):
                            series.append(
                                dict(
                                    group=family,
                                    night=a,
                                    hour=hours[tail][i],
                                    baseline=den[i],
                                    **{k: v[i] for k, v in errs.items()},
                                )
                            )
    save("timings", tab)
    save("phases", phase)
    save("wings", cross)
    save("wings_dates", series)


if __name__ == "__main__":
    run()
