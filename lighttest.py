"""Nonlinear sum response versus direct timing, with a pre-sector spectral fit."""

from shared import *
from phot import parts
from scipy.optimize import least_squares


def angle(z):
    return np.angle(z) / (2 * np.pi)


def vec(z):
    return np.stack([np.real(z), np.imag(z)], axis=-1)


def clock(t, m):
    return 2 * np.pi * (m[0] * t + 0.5 * m[1] * t * t)


def waves(u, fs):
    return design(u, [(f, 0) for f in fs])


def residual(a, q):
    return a - q @ (q.T @ a)


def projection(H):
    return np.linalg.qr(H)[0]


def solve_visit(tt, y, H, slow, m):
    finite(tt, y, H)
    center = np.mean(tt)
    t = tt - center
    z = np.array([x[0] for x in slow])
    T = design(tt, m)

    def fit(f, details=False):
        P = np.c_[H, T, waves(t, f)]
        c = np.linalg.lstsq(P, y, rcond=None)[0]
        r = y - P @ c
        if not details:
            return r
        return c, P, r

    fs = least_squares(fit, z, bounds=(z - 0.009, z + 0.009), ftol=1e-11, gtol=1e-9).x
    c, P, r = fit(fs, True)
    # Linearized joint residual bootstrap includes covariance of all three local frequencies, A and B.
    grad = (P[:, -5::2] * c[-6::2] - P[:, -6::2] * c[-5::2]) * (2 * np.pi * t[:, None])
    J = np.linalg.pinv(np.c_[P, grad])
    fsum = fs[1] + fs[2]
    H0 = np.c_[H, T[:, 2:], waves(t, fs)]
    Q = projection(H0)
    W = residual(T[:, :2], Q)
    U = residual(waves(t, [fsum]), Q)
    corr = np.linalg.svd(projection(U).T @ projection(W), compute_uv=False)
    Y = residual(y, Q)
    # Force the A term to the parent sum, on the same centered clock as its parents.
    # With sine+cosine coefficients, arbitrary phase constants are absorbed into one complex multiplier.
    a = np.linalg.lstsq(U, Y, rcond=None)[0]
    R = np.c_[H0, waves(t, [fsum])]
    inv = np.linalg.pinv(R)
    pars = inv @ y
    # Derivative of the constrained fit, including re-estimating all parents and their sum.
    # d beta = R+ (dy - dR beta) + (R' R)^-1 dR' residual
    delta = np.zeros((8, 3))
    for k in range(3):
        dR = np.zeros_like(R)
        for i in [k, 3] if k else [0]:
            h = R[:, R.shape[1] - 8 + 2 * i : R.shape[1] - 6 + 2 * i]
            dR[:, R.shape[1] - 8 + 2 * i : R.shape[1] - 6 + 2 * i] = np.c_[
                h[:, 1], -h[:, 0]
            ] * (2 * np.pi * t[:, None])
        delta[:, k] = (-inv @ (dR @ pars) + (inv @ inv.T) @ (dR.T @ (y - R @ pars)))[
            -8:
        ]
    response = inv[-8:] + delta @ J[-3:]
    J = np.vstack([response, J[-3:]])
    z0 = pars[-8::2] + 1j * pars[-7::2]
    p = z0[1] * z0[2]
    K = z0[3] / p
    # A literal instantaneous product also predicts an equal-amplitude difference term.
    hh = np.c_[P, waves(t, [fs[2] - fs[1]])]
    diff = np.linalg.lstsq(hh, y, rcond=None)[0][-2:]
    ca = c[-10] + 1j * c[-9]
    amp = abs(ca)
    return dict(
        center=center,
        t=t,
        r=r,
        J=J,
        c=pars[-8:],
        fs=fs,
        ratio=K,
        sumZ=z0[3],
        product=p,
        carrier=ca,
        meanFreq=m[0, 0] + center * m[0, 1],
        baseline=Y,
        direct=W,
        sumDesign=U,
        row=dict(
            n=len(y),
            span=np.ptp(tt),
            freq1=fs[0],
            freq2=fs[1],
            freq3=fs[2],
            sum=fsum,
            A=m[0, 0] + center * m[0, 1],
            diff=fsum - m[0, 0] - center * m[0, 1],
            low1=abs(c[-6] + 1j * c[-5]),
            low2=abs(c[-4] + 1j * c[-3]),
            low3=abs(c[-2] + 1j * c[-1]),
            ampA=amp,
            ampB=abs(c[-8] + 1j * c[-7]),
            ampSum=abs(z0[3]),
            ampDifference=np.linalg.norm(diff),
            minCosine=corr.min(),
            fitSum=score(Y, U @ a),
            fitA=score(Y, W @ vec(ca)),
        ),
    )


def resample(v, width, seed, count=3000):
    t = v["t"]
    _, idx = np.unique(np.floor((t - t.min()) / width), return_inverse=True)
    # Signs on continuous time blocks. The polynomial on each side of the sector break is independent.
    block = np.stack(
        [v["J"][:, idx == j] @ v["r"][idx == j] for j in range(idx.max() + 1)]
    )
    err = np.random.default_rng(seed).choice([-1.0, 1.0], (count, len(block))) @ block
    b = err[:, :-3] + v["c"]
    f = err[:, -3:] + v["fs"]
    local = b[:, ::2] + 1j * b[:, 1::2]
    q = local[:, 3] / (local[:, 1] * local[:, 2])
    return f, q


def block_checks(t, y, v):
    # Compare the predicted vector against sign reversals of the residual light in contiguous blocks.
    # Exact enumeration for the few-block case. Each time segment stays intact.
    for width in (0.75, 1.5, 2.5, 4):
        for offset in (0, 0.25, 0.5, 0.75):
            _, indices = np.unique(
                np.floor((t - t.min()) / width + offset), return_inverse=True
            )
            sums = np.bincount(indices, weights=y * v)
            n = len(sums)
            if n <= 15:
                signs = 1 - 2 * ((np.arange(2**n)[:, None] >> np.arange(n)) & 1)
            else:
                signs = np.random.default_rng(803 + n).choice([-1, 1], size=(20000, n))
                signs[0] = 1
            rank = int(np.sum(signs @ sums >= sums.sum() - 1e-8))
            yield dict(
                days=width,
                offset=offset,
                n=n,
                total=len(signs),
                rank=rank,
                fraction=rank / len(signs),
            )


def run():
    checks = []
    d, t, g, w, Y, x, yr = data(2447.70)
    keep = t < 2447.70
    models = {}
    for j in [0, 1, -1, 2]:
        s = initial(0, j)[:2]
        models[j] = timing(t[keep], g[keep], w[keep], Y[keep], seed=s)
    m = models[0]
    tab = []
    fit = []
    errors = []
    transfer = []
    for src in ["own", "SAP"]:
        for order in [3, 1, 5]:
            raw = [parts(src, order, k) for k in [42, 70]]
            for tt, _, _, _ in raw:
                assert t[keep].max() < tt.min()
            pairs = [solve_visit(*a, m) for a in raw]
            u, v = pairs
            args = dict(source=src, degree=order)
            for i, r in enumerate(pairs):
                tab.append(dict(**args, sector=[42, 70][i], **r["row"]))
            pred = v["product"] * u["ratio"]
            phase = angle(v["sumZ"] / pred)
            summ = score(v["baseline"], v["sumDesign"] @ vec(pred))
            direct = score(v["baseline"], v["direct"] @ vec(u["carrier"]))
            fit.append(
                dict(
                    **args,
                    productRatio=abs(v["product"] / u["product"]),
                    actualRatio=abs(v["sumZ"] / u["sumZ"]),
                    predicted=abs(pred),
                    observed=abs(v["sumZ"]),
                    phaseGap=phase,
                    multiplierRatio=abs(v["ratio"] / u["ratio"]),
                    sumTransfer=summ,
                    directTransfer=direct,
                    unitTransfer=score(
                        v["baseline"],
                        v["sumDesign"] @ vec(pred * abs(u["sumZ"] / pred)),
                    ),
                )
            )
            for j, width in enumerate([0.75, 1.5, 2.5]):
                f, a = resample(u, width, 6666 + j)
                h, b = resample(v, width, 9991 + j)
                change = (b / a) / (v["ratio"] / u["ratio"])
                spread = phase + angle(change)
                vals = dict(**args, block=width)
                for key, arr in [
                    ("gap", spread),
                    ("K", abs(b / a)),
                    ("d2", h[:, 1] - f[:, 1]),
                    ("sum42", f[:, 1:].sum(1) - u["meanFreq"]),
                    ("sum70", h[:, 1:].sum(1) - v["meanFreq"]),
                ]:
                    vals[key + "Lo"], vals[key + "Hi"] = np.quantile(
                        arr, [0.025, 0.975]
                    )
                errors.append(vals)
            for harm in [False, True]:
                # As in Study 17, transfer each B alternative separately, now with a fourth frequency near 4/d allowed.
                for sec, (tt, y, H, slow) in enumerate(raw):
                    slow = list(slow)
                    if harm:
                        slow = slow + [(2 * f, 0.0) for f, q in slow[1:]]
                    P = np.c_[H, design(tt, slow + [m[0]])]
                    X = design(tt, [val[1] for val in models.values()])
                    co = np.linalg.lstsq(np.c_[P, X], y, rcond=None)[0][-8:].reshape(
                        4, 2
                    )
                    if sec == 0:
                        prev = co
                        continue
                    for j, key in enumerate(models):
                        Q = projection(
                            np.c_[P, np.delete(X, [j * 2, j * 2 + 1], axis=1)]
                        )
                        y0 = residual(y, Q)
                        v0 = residual(X[:, 2 * j : 2 * j + 2], Q) @ prev[j]
                        if key == 0:
                            checks.extend(
                                dict(**args, harmonics=int(harm), **r)
                                for r in block_checks(tt, y0, v0)
                            )
                        transfer.append(
                            dict(
                                **args,
                                harmonics=int(harm),
                                alias=key,
                                trainDates=len(set(d[keep])),
                                lastSpectrum=t[keep].max(),
                                f=models[key][1, 0],
                                q=models[key][1, 1],
                                amp42=np.linalg.norm(prev[j]),
                                amp70=np.linalg.norm(co[j]),
                                phase=angle(complex(*co[j]) / complex(*prev[j])),
                                gain=score(y0, v0),
                            )
                        )
    save("slow", tab)
    save("product", fit)
    save("product_blocks", errors)
    save("pretransfer", transfer)
    save("preblocks", checks)


if __name__ == "__main__":
    run()
