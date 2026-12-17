"""Area conservation and its sensitivity to normalization, width and line selection."""

from panels import *


def select(x, lam, group):
    q = V - 14
    ctr = abs(q) < 54
    wing = (abs(q) > 88) & (abs(q) < 150)
    info = []
    widths = []
    for j, y in enumerate(np.median(x[:181], axis=0)):
        depth = 1 - y[ctr].min() / np.percentile(y, 90)
        offset = q[ctr][np.argmin(y[ctr])]
        span = np.ptp(y[wing])
        keep = (
            offset >= -10
            and offset <= 10
            and depth > 0.025
            and span < 0.012
            and group[j] in ("core", "new")
        )
        H = np.stack([np.ones(len(V)), q], axis=1)
        baseline = H @ np.linalg.lstsq(H[wing], y[wing], rcond=None)[0]
        ew = (1 - y / baseline)[abs(q) <= 76].sum()
        info.append(
            dict(
                group=group[j],
                line=lam[j],
                offset=offset,
                depth=depth,
                span=span,
                EW_kms=ew,
                keep=int(keep),
            )
        )
        widths.append(ew)
    return info, np.array([bool(r["keep"]) for r in info]), np.array(widths)


def compute(d, g, t, w, y, terms, ids):
    rows = []
    for name, j in [
        ("all", g >= 0),
        ("La Silla", g < 2),
        ("HARPS", g == 0),
        ("FEROS", g == 1),
        ("ESPRESSO", g == 2),
    ]:
        Y = winsor(y[j], d[j], g[j])
        W = weight(d[j])
        H = np.c_[obs(g[j]), design(t[j], terms)]
        coeff = reg(H, Y, W)[-4:]
        z = coeff[::2] + 1j * coeff[1::2]
        for k, a in enumerate(ids):
            rows.append(
                dict(
                    line=a,
                    site=name,
                    A=abs(z[0, k]),
                    phaseA=np.angle(z[0, k]) / (2 * np.pi),
                    B=abs(z[1, k]),
                    phaseB=np.angle(z[1, k]) / (2 * np.pi),
                )
            )
    return rows


def run():
    d, t, g, x, lam, group = load()
    terms = law()
    info, keep, ew = select(x, lam, group)
    save("selection", info)
    print("isolated", lam[keep])
    w = weight(d)
    out = []
    boots = []
    q = V - 14
    for degree, inner in [(1, 91), (0, 91), (2, 91), (1, 110), (1, 80)]:
        z = prep(d, g, x[:, keep], inner, degree)
        for limit in [68, 76, 85]:
            area = -z[:, :, abs(q) <= limit].sum(2) / ew[keep] * 1e6
            Y = np.c_[area, area.mean(1), np.median(area, 1)]
            rr = compute(d, g, t, w, Y, terms, list(lam[keep]) + ["mean", "median"])
            for r in rr:
                out.append(dict(degree=degree, inner=inner, limit=limit, **r))
            if limit == 76 and inner == 91 and degree == 1:
                for name, ix in [
                    ("all", g >= 0),
                    ("La Silla", g < 2),
                    ("ESPRESSO", g == 2),
                ]:
                    a = winsor(Y[ix, -2:], d[ix], g[ix])
                    H = np.c_[obs(g[ix]), design(t[ix], terms)]
                    W = weight(d[ix])
                    years, ind = np.unique([s[:4] for s in d[ix]], return_inverse=True)
                    beta = reg(H, a, W)[-4:]
                    b = np.array(
                        [
                            reg(H, a, W * row[ind])[-4:]
                            for row in draws(len(years), 3000)
                        ]
                    )
                    for j, key in enumerate(["mean", "median"]):
                        for k, term in enumerate("AB"):
                            val = beta[2 * k : 2 * k + 2, j]
                            u = b[:, 2 * k : 2 * k + 2, j]
                            err = np.linalg.norm(u - val, axis=1)
                            radius = np.quantile(err, 0.95)
                            boots.append(
                                dict(
                                    site=name,
                                    summary=key,
                                    term=term,
                                    amp=np.linalg.norm(val),
                                    radius=radius,
                                    lower=max(0, np.linalg.norm(val) - radius),
                                    upper=np.linalg.norm(val) + radius,
                                )
                            )
    save("area", out)
    save("area_error", boots)


if __name__ == "__main__":
    run()
