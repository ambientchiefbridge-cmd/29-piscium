"""Optional FITS extraction. The compact spectra in release.npz suffice for all signal tests."""

from pathlib import Path
import sys, hashlib, csv
import numpy as np
from scipy.ndimage import gaussian_filter1d as sm, median_filter
from astropy.io import fits

D = Path(__file__).resolve().parent
C = 299792.458
V = np.arange(-200.0, 201.0)
# Rounded line centers chosen by eye from a static stack. Labels are for grouping, not identifications of blends.
sets = {
    "core": [4481.2, 5018.44, 5169.03, 4128.054, 6347.109, 6371.371],
    "new": [
        3853.67,
        3856.02,
        3862.59,
        3900.3,
        3913.45,
        4173.46,
        4178.86,
        4233.17,
        4267.2,
        4303.2,
        4351.8,
        4395.4,
        4417.07,
        4508.3,
        4515.34,
        4520.22,
        4522.63,
        4533.97,
        4549.55,
        4555.63,
        4571.95,
        4583.83,
        4587.99,
        4629.34,
        5001.7,
        5041.0,
        5056.04,
        5100.68,
        5227.2,
        5234.62,
        5253.47,
        5264.35,
        5275.83,
        5291.99,
        5362.87,
        5386.99,
        5425.26,
        5534.9,
    ],
    "helium": [
        4009.26,
        4026.19,
        4120.84,
        4143.76,
        4387.93,
        4437.55,
        4471.48,
        4713.15,
        4921.93,
        5015.68,
        5047.74,
        5875.62,
    ],
    "hydrogen": [4101.74, 4340.47, 4861.33, 6562.81],
    "other": [3933.66, 5889.95, 5895.92],
}
lam = np.array(sum(sets.values(), []))
typeid = np.array([k for k, v in sets.items() for _ in v])


def read(s):
    return list(csv.DictReader((D / (s + ".csv")).open(encoding="utf-8-sig")))


def full(old, cache, south_only=False):
    import raw as R

    obs = read("observations")

    def path(r, cache):
        p = next(
            p
            for k in cache
            if (p := k / (r["id"].replace(":", "_") + ".fits")).exists()
        )
        assert R.digest(p) == r["sha256"]
        return p

    x = []
    audit = []
    for r in obs[:272]:
        with fits.open(path(r, old)) as h:
            a = h[1]
            field = "WAVE_AIR" if "WAVE_AIR" in a.columns.names else "WAVE"
            n = str(a.columns.names.index(field) + 1)
            assert (
                a.header["TUCD" + n] == "em.wl;obs.atmos"
                and a.header["TUNIT" + n].lower() == "angstrom"
            ), (r["id"], field)
            w = a.data[field][0].astype("f8")
            assert np.all(np.diff(w) > 0)
            audit.append(
                dict(
                    id=r["id"],
                    instrument=r["instrument"],
                    night=r["night"],
                    pipeline=h[0].header.get("PROCSOFT", ""),
                    field=field,
                    ucd=a.header["TUCD" + n],
                    system=h[0].header["SPECSYS"],
                    shiftKmS=np.median((a.data["WAVE"][0] / w - 1) * C),
                )
            )
            y = h[1].data["FLUX"][0].astype("f8")
            assert h[0].header["SPECSYS"] == "BARYCENT"
            res = h[0].header.get(
                "SPEC_RES", 115000 if r["instrument"] == "HARPS" else 48000
            )
            z = np.interp(lam[:, None] * (1 + V / C), w, y)
            z /= np.nanmedian(z, axis=1)[:, None]
            x.append(
                sm(
                    z,
                    C / 2.355 * np.sqrt(max(1 / 32000**2 - 1 / res**2, 1e-12)),
                    axis=-1,
                )
            )
    x = np.array(x)
    print("La Silla", x.shape, np.isfinite(x).mean(), flush=True)
    np.savez_compressed(D / "south.npz", x=x.astype("f4"), lam=lam, group=typeid)
    with (D / "headers.csv").open("w", encoding="utf8", newline="") as f:
        cr = csv.DictWriter(f, fieldnames=audit[0])
        cr.writeheader()
        cr.writerows(audit)
    if south_only:
        return
    wave = R.vac2air(fits.getdata(cache / "wave.fits").reshape(85, 2, -1).mean(1))
    ii = (np.abs(wave[:, 4310, None] - lam)).argmin(0)
    R.ids = list(2 * ii)
    ref = wave[ii]
    ctr = np.array([np.argmin(abs(y - l)) // 2 + 26 for l, y in zip(lam, ref)])
    print("rows", min(ctr), max(ctr), flush=True)
    assert min(ctr) > 375 and max(ctr) < 4225
    with R.compressed(path(read("sources18")[0], [cache])) as h:
        co = {k: R.trace(R.strip(h, k), k) for k in (1, 2)}
    rows = read("sources71") + read("sourcesrepeat")
    c = []
    for r in rows:
        with R.compressed(path(r, [cache])) as h:
            assert h[0].header["ARCFILE"] == r["id"] + ".fits"
            a, _, _, yy = R.grab(h, co, ctr)
            c.append(a.astype("f4"))
        print(len(c), r["kind"], np.median(a), flush=True)
    assert [r["id"] for r in rows if r["kind"] == "star"] == [
        r["id"] for r in obs[272:]
    ]
    np.savez_compressed(D / "additional.npz", counts=c, order=R.ids, wave=ref, pos=yy)


if __name__ == "__main__":
    a, b, c, folder = map(Path, sys.argv[1:5])
    sys.path.insert(0, str(folder))
    full([a, b], c, "--south" in sys.argv)
