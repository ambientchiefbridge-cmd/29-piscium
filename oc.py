"""Phase diagnostics using both velocity patterns together. Positive O-C means late."""

from shared import *
from datetime import datetime
from acceleration import joint

LABEL = ["HARPS", "FEROS", "ESPRESSO"]


def wrap(x):
    return (x + 0.5) % 1 - 0.5


def shapes(t, law, b):
    # sin(phi-d)*s + cos(phi-d)*c = cos(d)*(sin*s+cos*c)+sin(d)*(sin*c-cos*s)
    V = design(t, law)
    return np.stack(
        [
            value
            for i in [0, 2]
            for value in [
                V[:, i : i + 2] @ b[i : i + 2],
                V[:, i : i + 2] @ np.stack([b[i + 1], -b[i]]),
            ]
        ],
        axis=-1,
    )


def fit_lags(z, h, w):
    finite(z, h, w)
    M = h.reshape(-1, 4)
    W = np.repeat(np.sqrt(w), z.shape[1])
    coef, _, rank, s = np.linalg.lstsq(W[:, None] * M, W * z.ravel(), rcond=None)
    if rank != 4:
        raise ValueError("unidentifiable quadratures")
    return coef[::2] + 1j * coef[1::2], s[0] / s[-1]


def blocks(r, d, w, h):
    # Sufficient statistics of whole dates. Only the tested epochs are resampled.
    ids = np.unique(d)
    matrices = []
    rhs = []
    for date in ids:
        k = d == date
        W = np.repeat(np.sqrt(w[k]), r.shape[1])
        M = h[k].reshape(-1, 4) * W[:, None]
        matrices.append(M.T @ M)
        rhs.append(M.T @ (W * r[k].ravel()))
    draws = p.draws(len(ids), 2000)
    a = np.linalg.solve(
        np.einsum("ij,jkl->ikl", draws, matrices), (draws @ np.array(rhs))[:, :, None]
    )[:, :, 0]
    return a[:, ::2] + 1j * a[:, 1::2]


def lag(z):
    return np.angle(z) / (2 * np.pi)


def run():
    d, t, g, w, Y, x, yr = data()
    m = joint(t, g, w, Y, "free")
    output = []
    epoch = []
    ext = []

    def basis(train, test, law):
        co = reg(np.c_[obs(g[train]), design(t[train], law)], Y[train], w[train])
        assert len(co) == 7
        return Y[test] - co[g[test]], shapes(t[test], law, co[-4:])

    def measure(train, test, law, tag, store, ci=False):
        days = d[test]
        u = t[test]
        wt = weight(days)
        r, H = basis(train, test, law)
        z, cond = fit_lags(r, H, wt)
        center = np.average(u, weights=wt)
        reps = blocks(r, days, wt, H) if ci and len(np.unique(days)) >= 3 else None
        for k, s in enumerate("AB"):
            cyc = lag(z[k])
            f, q = law[k]
            offset = cyc * 24 / (f + q * center)
            lo = hi = ""
            if reps is not None:
                lo, hi = offset + np.quantile(
                    lag(reps[:, k] / z[k]), [0.025, 0.975]
                ) * 24 / (f + q * center)
            store.append(
                dict(
                    epoch=tag,
                    sites="/".join(LABEL[a] for a in np.unique(g[test])),
                    dates=len(np.unique(days)),
                    n=len(u),
                    wave=s,
                    btjd=center,
                    amp=abs(z[k]),
                    phase=cyc,
                    delayHours=offset,
                    lo=lo,
                    hi=hi,
                    condition=cond,
                    f=f,
                    q=q,
                )
            )

    for year in np.unique(yr):
        test = yr == year
        measure(~test, test, m, str(year), epoch, True)
        for k in np.unique(g[test]):
            for day in np.unique(d[test & (g == k)]):
                measure(~test, (d == day) & (g == k), m, day, output)
    for j, (first, last) in enumerate(
        [
            (2004, 2008),
            (2009, 2012),
            (2013, 2016),
            (2017, 2020),
            (2021, 2023),
            (2024, 2026),
        ]
    ):
        target = (yr >= first) & (yr <= last)
        train = ~target
        for kind in ["steady", "free"]:
            law = joint(t[train], g[train], w[train], Y[train], kind)
            name = f"{first}-{last} {kind}"
            measure(train, target, law, name, ext, True)
            if j == 0:
                for k in [0, 1]:
                    measure(train, target & (g == k), law, name + " by site", ext, True)
    save("oc_dates", output)
    save("oc_years", epoch)
    save("oc_eras", ext)

    with (ROOT / "catalogs/header_times.csv").open(encoding="utf8") as f:
        headers = list(csv.DictReader(f))
    audit = []
    for r, o in zip(headers, p.read("observations"), strict=True):
        if r["id"] != o["id"]:
            raise ValueError("unaligned products")
        start = datetime.fromisoformat(r["start"])
        seconds = (start - datetime(1858, 11, 17)).total_seconds()
        bt = float(o["btjd"])
        audit.append(
            dict(
                index=o["index"],
                site=o["instrument"],
                night=o["night"],
                mjdMinusDateSec=86400 * float(r["mjd"]) - seconds,
                provenanceSec=(
                    start - datetime.fromisoformat(r["provenance"])
                ).total_seconds(),
                bjdSec=(float(r["recomputedBTJD"]) - bt) * 86400,
                lstSec=wrap((float(r["calculatedLST"]) - float(r["sidereal"])) / 86400)
                * 86400,
                airmassDelta=float(r["calculatedAirmass"]) - float(r["airmass"]),
                pipelineSec=(float(r["pipelineBJD"]) - 2457000 - bt) * 86400
                if r["pipelineBJD"]
                else "",
                durationSec=(float(r["end"]) - float(r["mjd"])) * 86400
                - float(r["exposure"])
                if r["end"]
                else "",
            )
        )
    save("clock", audit)


if __name__ == "__main__":
    run()
