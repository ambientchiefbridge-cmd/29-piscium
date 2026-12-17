"""Optimistic bounds for passively advected, long-lived changes in absorption strength."""

from area import select
from panels import *
from scipy.optimize import least_squares
from scipy.special import roots_legendre


def geometry(vs, R, f, step=2):
    # Two latitude centers uniquely specify equatorial frequency and the sine-squared shear.
    m, n, u, v = np.meshgrid(
        np.arange(1, 9),
        np.arange(1, 9),
        np.arange(0, 90, step),
        np.arange(0, 90, step),
        indexing="ij",
    )
    i = u != v
    m, n, u, v = (a[i] for a in [m, n, u, v])
    a, b = np.sin(np.deg2rad([u, v])) ** 2
    dnu = (f[0] / m - f[1] / n) / (b - a)
    nu = f[0] / m + dnu * a
    k = vs * 86400 / (2 * np.pi * R * 695700)
    ok = (nu >= k) & (np.abs(dnu) <= 0.35 * nu) & (nu < 2.5)
    return np.array([nu[ok], dnu[ok], k / nu[ok], m[ok], n[ok], u[ok], v[ok]])


def inputs():
    d, t, g, x, l, group = load()
    _, ix, ew = select(x, l, group)
    y = prep(d, g, x[:, ix]).mean(1)
    train = g < 2
    w = weight(d)
    v = V
    Y = np.median(x[g == 0][:, ix, :], 0).mean(0)

    def F(p):
        rv, vs, sig, g0, b0, b1 = p
        mu = np.sqrt(np.maximum(0, 1 - ((v - rv) / vs) ** 2))
        h = smooth(1.2 * mu + 0.2 * np.pi * mu**2, sig)
        h /= h.sum()
        return b0 * (1 - g0 * h) + b1 * (v - 14) / 100 - Y

    r = least_squares(
        lambda p: F(p)[abs(v - 14) < 105],
        [14, 55, 6, 5, 1, 0],
        loss="soft_l1",
        f_scale=0.00015,
    )
    return d, t, g, w, train, y, r.x


def profiles(d, t, g, w, j, y, width, terms):
    a = y - smooth(y, width, axis=1) if width else y
    Y, Z = prep_subset(a[:, USE], d, g, w)
    b, p = fit(Y, d, t, g, w, terms)
    ref = b[::2] + 1j * b[1::2]
    return ref, center(design(t[~j], terms), w[~j]), Z, w[~j]


def kernel(ref, vs, sig, rv, ew, width):
    # Projection of one normalized local absorption profile onto a measured complex line profile.
    # A high-pass filtered Gaussian is a difference of two Gaussians.
    grid = np.linspace(-105, 105, 2101)
    dist = V[USE][None] - rv - grid[:, None]

    def gaussian(s):
        return np.exp(-0.5 * (dist / s) ** 2) / (np.sqrt(2 * np.pi) * s)

    z = gaussian(sig)
    if width:
        z -= gaussian(np.hypot(sig, width))
    return grid, -ew * z @ ref.conj() / np.linalg.norm(ref) ** 2


def extent(G, F, T, tol, vs, proj, nlat=5, nphi=64):
    # A latitude can carry harmonic m of the pattern only while its phase stays near that of the central track.
    # Allow independently favorable complex amplitudes at every latitude, including in the other hemisphere.
    gauss, weights = roots_legendre(nlat)
    phi = np.arange(nphi) * (np.pi * 2 / nphi)
    sp = np.sin(phi)
    cp = np.cos(phi)
    out = []
    for k, f in enumerate(F):
        grid, p = proj[k]
        result = []
        for q in range(0, G.shape[1], 512):
            nu, dnu, si, m, n, _, _ = G[:, q : q + 512]
            if k:
                m = n
            a = (nu - f / m) / dnu
            h = tol / (T * m * abs(dnu))
            low, high = np.sqrt(np.clip([a - h, a + h], 0, 1))
            ci = np.sqrt(1 - si**2)
            phase = np.exp(-1j * m[:, None] * phi)
            total = 0
            for x, w in zip(gauss, weights):
                mu = 0.5 * ((high + low) + x * (high - low))
                cl = np.sqrt(1 - mu**2)
                speed = vs * cl * (1 - dnu * mu**2 / nu)
                val = np.interp(speed[:, None] * sp, grid, p)
                for sign in (1, -1):
                    z = np.maximum(
                        0, (cl * si)[:, None] * cp + sign * (mu * ci)[:, None]
                    )
                    integrand = z * (0.6 + 0.4 * z) * phase * val
                    total += np.abs(integrand.mean(1)) * w * 0.5 * (high - low)
            # 2*pi in longitude divided by pi*(1-u/3). Semi-amplitude up to twice local mean.
            result.append(total * 4 / (1 - 0.4 / 3))
        out.append(np.concatenate(result))
    return np.array(out)


def describe(G, i):
    nu, dnu, si, m, n, a, b = G[:, i]
    return dict(
        mA=int(m),
        mB=int(n),
        latA=a,
        latB=b,
        spin=nu,
        alpha=dnu / nu,
        inclination=np.degrees(np.arcsin(si)),
    )


def run():
    d, t, g, w, j, y, params = inputs()
    rv, v0, s0, e0, b0, b1 = params
    T = np.ptp(t)
    save(
        "mean_line",
        [dict(center=rv, projected=v0, gaussian=s0, EW=e0, baseline=b0, slope=b1)],
    )
    out = []
    # Test upper envelope over geometry, optimizing the smaller of the two fractional projections.
    for name, vs, sig, R, mult, width, alias in [
        ("standard", v0, s0, 3.4, 1, 14, "free"),
        ("unfiltered", v0, s0, 3.4, 1, 0, "free"),
        ("sharper", v0, 5.0, 3.4, 1, 14, "free"),
        ("wide", 68.0, 6.0, 3.4, 1, 14, "free"),
        ("radius", v0, s0, 3.6, 1, 14, "free"),
        ("fast B", v0, s0, 3.4, 1, 14, "alias 0 1"),
        ("slow B", v0, s0, 3.4, 1, 14, "alias 0 -1"),
    ]:
        terms = law(alias)
        f = terms[:, 0]
        ref, *_ = profiles(d, t, g, w, j, y, width, terms)
        P = [kernel(z, vs, sig, rv, e0 * mult, width) for z in ref]
        G = geometry(vs, R, f)
        for ndays in (
            [365.25, 3 * 365.25, 10 * 365.25, T] if name == "standard" else [T]
        ):
            for step, nlat, nphi in (
                [(2, 5, 64), (1, 8, 128)]
                if name == "standard" and ndays == T
                else [(2, 5, 64)]
            ):
                if step == 1:
                    G = geometry(vs, R, f, step)
                for tol in (
                    [0.25, 0.5, 1]
                    if name == "standard" and ndays == T and step == 2
                    else [0.5]
                ):
                    q = extent(G, f, ndays, tol, vs, P, nlat, nphi)
                    worst = q.min(0)
                    i = worst.argmax()
                    out.append(
                        dict(
                            case=name,
                            vs=vs,
                            sigma=sig,
                            radius=R,
                            width=width,
                            days=ndays,
                            tolerance=tol,
                            step=step,
                            grid=G.shape[1],
                            bound=worst[i],
                            projA=q[0, i],
                            projB=q[1, i],
                            **describe(G, i),
                        )
                    )
                    print(
                        name, ndays, step, tol, G.shape, round(worst[i], 4), flush=True
                    )
    save("shear", out)


if __name__ == "__main__":
    run()
