"""Unresolved, co-centered rigidly rotating components. Each has its own angular rate and inclination."""

from itertools import combinations
from shared import *
import shear, surface
from acceleration import joint


def options(vs, rv, sigma, ew, f):
    tags, mat = surface.bank(vs, rv, sigma, f)
    valid = [
        i
        for i, a in enumerate(tags)
        if a[0] == "rotating line depth" and a[3].endswith("/10")
    ]
    # Unit relative local contrast in a Gaussian line. Actual contribution diluted by its light fraction.
    kernels = -surface.projected(mat[valid], 14) * ew / (sigma * np.sqrt(2 * np.pi))
    return [tags[i] for i in valid], kernels


def belts(tags, W, b, fraction):
    grid = np.arange(-90, 90.5, 0.5)
    best = 1e100
    total = 0
    for m in sorted(set(a[2] for a in tags)):
        js = [i for i, a in enumerate(tags) if a[2] == m]
        if len(js) < 3:
            continue
        pks = np.array(list(combinations(js, 3)))
        total += len(pks)
        basis = W[pks] * fraction
        lat = np.array([int(a[3].split("/")[0]) for a in tags])[pks]
        belts = np.exp(-0.5 * ((grid - lat[:, :, None]) / 10) ** 2)
        for ridge in [1e-9, 1e-6, 1.0e-4]:
            # Project toward an admissible surface map by contracting the whole solution along its complex direction.
            gram = basis.conj() @ basis.transpose(0, 2, 1)
            c = np.linalg.solve(
                gram + ridge * np.eye(3), (basis.conj() @ b)[:, :, None]
            )[:, :, 0]
            amp = np.abs((belts * c[:, :, None]).sum(1)).max(1)
            c /= np.maximum(1, amp)[:, None]
            q = (basis * c[:, :, None]).sum(1)
            ss = np.sum(abs(q - b) ** 2, axis=1)
            i = ss.argmin()
            if ss[i] < best:
                best = ss[i]
                res = (q[i], m, tags[js[0]][1], min(1.0, amp[i]))
    return (*res, total)


def run():
    d, t, g, w, j, y, params = shear.inputs()
    rv, v0, s0, e0, _, _ = params
    raw = (y - p.smooth(y, 14, axis=1))[:, p.USE]
    x = p.winsor(raw[j], d[j], g[j])
    result = []
    for model in ["steady", "opposite", "free"]:
        terms = joint(t[j], g[j], w[j], x, model)
        ref, H, Z, wt = shear.profiles(d, t, g, w, j, y, 14, terms)

        def errors(z):
            Q = H @ np.stack([z.real, z.imag], axis=1).reshape(4, -1)
            return p.perday(((Z - Q) ** 2).sum(1), d[~j], wt)

        den = p.perday((Z**2).sum(1), d[~j], wt)
        for vs, sig in [(v0, s0), (60.0, 6.0), (68.0, 6.0)]:
            bank = [options(vs, rv, sig, e0, f) for f, r in terms]
            tags, K = surface.bank(vs, rv, sig, terms[0, 0])
            u = surface.projected(
                K[tags.index(("horizontal velocity", 60.0, 2, 2))][None], 14
            )[0]
            wave = errors(
                np.stack([u * (u.conj() @ a) / np.linalg.norm(u) ** 2 for a in ref])
            )
            for fraction in [0.25, 0.5, 0.75]:
                r = [
                    belts(*q, b, s)
                    for q, b, s in zip(bank, ref, [fraction, 1 - fraction])
                ]
                loss = errors(np.stack([a[0] for a in r]))
                lo, hi = p.interval(loss - wave, den, p.draws(len(loss)))
                result.append(
                    dict(
                        model=model,
                        vs=vs,
                        sigma=sig,
                        lightA=fraction,
                        mA=r[0][1],
                        mB=r[1][1],
                        incA=r[0][2],
                        incB=r[1][2],
                        ampA=r[0][3],
                        ampB=r[1][3],
                        mapsA=r[0][4],
                        mapsB=r[1][4],
                        twin=1 - loss.sum() / den.sum(),
                        wave=1 - wave.sum() / den.sum(),
                        empirical=1 - errors(ref).sum() / den.sum(),
                        waveGain=(loss - wave).sum() / den.sum(),
                        lo=lo,
                        hi=hi,
                    )
                )
    save("twins", result)


if __name__ == "__main__":
    run()
