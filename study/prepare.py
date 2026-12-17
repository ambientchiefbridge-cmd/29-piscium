"""Create line arrays without using any timings for the calibrations."""

from core import np, D, read, save, smooth
from scipy.ndimage import median_filter
from scipy.optimize import minimize_scalar

C = 299792.458
v = np.arange(-200.0, 201.0)


def calibrate():
    with np.load(D / "south.npz") as a:
        x = a["x"].astype(float)
        lam = a["lam"]
        group = a["group"]
    with np.load(D / "additional.npz") as a:
        wave, pos, counts, o = [a[k] for k in ("wave", "pos", "counts", "order")]
    rows = read("sources71") + read("sourcesrepeat")
    sel = np.array([r["kind"] == "star" for r in rows])
    b = np.array([float(r["berv"]) for r in rows if r["kind"] == "star"])
    y = counts[sel] / np.maximum(1, np.median(counts[~sel], axis=0))
    med = median_filter(y, (1, 1, 5))
    y = np.where(abs(y - med) > 0.055 * abs(med), med, y)
    tar = np.median(x[:181], axis=0)
    field = (v >= -93) & (v <= 121)
    base = np.linalg.qr(np.stack([np.ones(field.sum()), v[field], v[field] ** 2], 1))[0]
    out = []
    profiles = []
    for k in range(len(lam)):

        def aligned(offset, pr=False):
            vel = (
                np.interp(pos[k] - offset, np.arange(wave.shape[1]), wave[k]) / lam[k]
                - 1
            ) * C
            z = np.stack([np.interp(v - d, vel, p) for d, p in zip(b, y[:, k])])
            z = smooth(z, C / 2.355 * np.sqrt(1 / 32000**2 - 1 / 138000**2), axis=-1)
            z /= np.median(z, axis=1)[:, None]
            a = tar[k, field]
            q = np.median(z, 0)[field]
            a = a - base @ (base.T @ a)
            q = q - base @ (base.T @ q)
            r = (a @ q) / np.linalg.norm(a) / np.linalg.norm(q)
            if pr:
                return z, r, (a @ q) / (a @ a)
            return -r

        shift = minimize_scalar(aligned, method="bounded", bounds=(2, 13)).x
        z, r, scale = aligned(shift, True)
        # Keep all panels. The central alignment can be checked on weak lines via the global-shift fit.
        out.append(
            dict(
                line=lam[k],
                group=group[k],
                order=o[k],
                shift=shift,
                static=r,
                atCommon=-aligned(7.6),
                scale=scale,
            )
        )
        profiles.append(z)
    save("alignment", out)
    obs = read("observations")
    assert [r["id"] for r in rows if r["kind"] == "star"] == [
        r["id"] for r in obs[272:]
    ]
    np.savez_compressed(
        D / "release.npz",
        lam=lam,
        group=group,
        d=[r["night"] for r in obs],
        t=[float(r["btjd"]) for r in obs],
        g=[["HARPS", "FEROS", "ESPRESSO"].index(r["instrument"]) for r in obs],
        x=np.concatenate([x, np.stack(profiles, axis=1)]).astype("f4"),
    )


if __name__ == "__main__":
    calibrate()
