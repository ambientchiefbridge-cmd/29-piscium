"""Profile grid from Study 16. Gaussian perturbations integrated over a rotating disk."""

from fit import *
from scipy.special import lpmv


R_km = 3.4 * 695700


def bank(vs, rv, sigma, f, ld=0.4, phot=False, mixed=False):
    # Integrate in strips of equal projected velocity, with 72 points across each chord.
    x = (np.arange(144) + 0.5) / 72 - 1
    r = np.sqrt(1 - x * x)
    y = r[:, None] * ((np.arange(72) + 0.5) / 36 - 1)
    z = np.sqrt(np.maximum(0, r[:, None] ** 2 - y * y))
    area = (1 - ld + ld * z) * r[:, None]
    weights = area / area.sum()
    x = x[:, None]
    shape0 = weights.sum(1)
    dv = V[:, None] - (rv + vs * x.T)
    gaussian = np.exp(-0.5 * (dv / sigma) ** 2)
    deriv = -dv * gaussian / sigma**2
    U = np.arange(-55, 86, 3)

    def geometry(i):
        si = np.sin(i)
        ci = np.cos(i)
        mu = np.clip(si * y + ci * z, -1, 1)
        phi = np.arctan2(x, si * z - ci * y)
        return si, ci, mu, phi

    shapes = []
    tags = []
    grad = []
    cont = []

    def add(typ, i, m, key, b, shift=False, total=0):
        cont.append(total)
        shapes.append(b)
        tags.append((typ, round(np.degrees(i), 3), m, key))
        grad.append(shift)

    # A constant radial-velocity shift gives a derivative of the whole mean line.
    add("rigid shift", 0, 0, 0, shape0, True)
    add("uniform depth", 0, 0, 0, shape0)
    # Any persistent spot map with rotation frequency f/m contributes at harmonic m.
    # Use separate Gaussian latitude belts, positive/negative, with widths 10 and 30 degrees.
    for m in range(1, 9):
        si = vs * 86400 * m / (2 * np.pi * R_km * f)
        if si > 1:
            continue
        i = np.arcsin(si)
        si, ci, mu, phi = geometry(i)
        lat = np.rad2deg(np.arcsin(mu))
        wave = weights * np.exp(-1j * m * phi)
        for ell in [10, 30]:
            for lat0 in range(-75, 76, 15):
                belt = np.exp(-0.5 * ((lat - lat0) / ell) ** 2)
                if (belt * weights).sum() < 0.001:
                    continue
                y0 = (wave * belt).sum(1)
                add("rotating line depth", i, m, f"{lat0}/{ell}", y0)
                add(
                    "rotating brightness",
                    i,
                    m,
                    f"{lat0}/{ell}",
                    y0 - y0.sum() * shape0,
                    total=y0.sum(),
                )
    for angle in [12, 20, 30, 40, 50, 60, 70, 80, 90]:
        i = np.deg2rad(angle)
        si, ci, mu, phi = geometry(i)
        for m in range(1, 9):
            wave = weights * np.exp(-1j * m * phi)
            old = np.zeros_like(mu)
            for degree in range(m, 9):
                p = lpmv(m, degree, mu)
                dp = (degree + m) * old - degree * mu * p
                old = p
                scalar = (wave * p).sum(1)
                radial = (wave * z * p).sum(1)
                horizontal = (
                    wave * (dp * (ci - z * mu) + 1j * m * si * x * p) / (1 - mu * mu)
                ).sum(1)
                add("surface contrast wave", i, m, degree, scalar)
                add("horizontal velocity", i, m, degree, horizontal, True)
                add("radial velocity wave", i, m, degree, radial, True)
                if mixed:
                    spin = vs * 86400 / (2 * np.pi * R_km * si)
                    for az in [m, -m]:
                        if f - az * spin <= 0.05:
                            continue
                        wave_ratio = (
                            10**3.85
                            / 1.0e5
                            / R_km
                            / ((f - az * spin) * 2 * np.pi / 86400) ** 2
                        )
                        r = radial + wave_ratio * horizontal
                        add("mixed", i, az, degree, r if az > 0 else np.conj(r), True)

    # Broadening before filtering. Lines shift under a velocity perturbation.
    a = np.array(shapes)
    j = np.array(grad)
    q = np.empty((len(a), len(V)), complex)
    q[j] = a[j] @ deriv.T
    q[~j] = a[~j] @ gaussian.T
    ix = np.linalg.norm(q, axis=1) > 1e-10
    if phot:
        return (
            [tag for tag, u in zip(tags, ix) if u],
            q[ix],
            np.array(cont)[ix],
            (gaussian @ shape0).max(),
        )
    return [tag for tag, u in zip(tags, ix) if u], q[ix]


def projected(W, width):
    return (W - smooth(W, width, axis=-1) if width else W)[:, 245:386:3]
