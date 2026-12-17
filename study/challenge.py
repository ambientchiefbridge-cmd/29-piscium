from shear import *
from surface import bank, projected


def scored(ref, tar, W, tags):
    # Restrict to elementary surface waves or velocity perturbations. Optimize the data-independent grid on La Silla.
    msk = np.linalg.norm(W, axis=1) > 1e-9
    ntags = [tag for tag, ix in zip(tags, msk) if ix]
    W = W[msk].copy()
    W /= np.linalg.norm(W, axis=1)[:, None]
    weights = W.conj() @ ref
    pred = W * weights[:, None]
    rows = []

    def add(tag, y):
        name, inc, m, key = tag
        rows.append(
            (
                name,
                inc,
                m,
                key,
                y,
                1 - np.linalg.norm(ref - y) ** 2 / np.linalg.norm(ref) ** 2,
                1 - np.linalg.norm(tar - y) ** 2 / np.linalg.norm(tar) ** 2,
            )
        )

    for name in sorted({q[0] for q in ntags}):
        j = max(
            [i for i, r in enumerate(ntags) if r[0] == name],
            key=lambda i: abs(weights[i]),
        )
        add(ntags[j], pred[j])
    for kind in ["rotating brightness", "rotating line depth"]:
        for num in [2, 3]:
            # A more flexible challenge. Independent complex Fourier contrasts in two or three belts at the same speed.
            from itertools import combinations

            best = 1e300
            pars = None
            for m in sorted(set(q[2] for q in ntags if q[0] == kind)):
                js = [
                    i
                    for i, r in enumerate(ntags)
                    if r[0] == kind and r[2] == m and r[3].endswith("/10")
                ]
                if len(js) < num:
                    continue
                pair = np.array(list(combinations(js, num)))
                z = W[pair]
                mat = z.conj() @ z.transpose(0, 2, 1)
                c = np.linalg.solve(mat + 0.001 * np.eye(num), weights[pair, None])
                trial = (c * z).sum(1)
                loss = np.linalg.norm(ref - trial, axis=1) ** 2
                k = loss.argmin()
                if loss[k] < best:
                    best = loss[k]
                    pars = (
                        (
                            kind + f" x{num}",
                            ntags[js[0]][1],
                            m,
                            " ".join([ntags[i][3].split("/")[0] for i in pair[k]]),
                        ),
                        trial[k],
                    )
            if pars:
                add(*pars)
    add(("empirical", "", 0, ""), ref)
    return rows


def run():
    d, t, g, w, j, y, params = inputs()
    rv, v0, s0, e0, b0, b1 = params
    out = []
    shapes = []
    for vs, sigma in [(v0, s0), (55, 6), (60, 6), (68, 6)]:
        grids = [bank(vs, rv, sigma, f) for f, q in law()]
        for width in [14, 0, 38]:
            ref, H, Z, wt = profiles(d, t, g, w, j, y, width, law())
            result = []
            for k, (tags, P) in enumerate(grids):
                U = projected(P, width)
                r = {row[0]: row[4] for row in scored(ref[k], ref[k], U, tags)}
                u = U[tags.index(("horizontal velocity", 60.0, 2, 2))]
                r["common 22"] = u * (u.conj() @ ref[k]) / np.linalg.norm(u) ** 2
                result.append(r)
            ss = {}
            for label in result[0]:
                pattern = np.array([r[label] for r in result])
                est = H @ np.stack((pattern.real, pattern.imag), axis=1).reshape(4, -1)
                ss[label] = perday(((Z - est) ** 2).sum(1), d[~j], wt)
                if (
                    width == 14
                    and vs == v0
                    and label
                    in (
                        "common 22",
                        "rotating line depth x3",
                        "rigid shift",
                        "empirical",
                    )
                ):
                    c = reg(H, Z, wt)
                    for k, key in enumerate("AB"):
                        for idx, v in enumerate(V[USE]):
                            shapes.append(
                                dict(
                                    term=key,
                                    kind=label,
                                    velocity=v,
                                    predReal=pattern[k, idx].real,
                                    predImag=pattern[k, idx].imag,
                                    testReal=c[2 * k, idx],
                                    testImag=c[2 * k + 1, idx],
                                )
                            )
            den = perday((Z**2).sum(1), d[~j], wt)
            for label, errors in ss.items():
                diff = errors - ss["common 22"]
                lo, hi = interval(diff, den, draws(len(den)))
                out.append(
                    dict(
                        vs=vs,
                        sigma=sigma,
                        width=width,
                        model=label,
                        score=1 - errors.sum() / den.sum(),
                        gainOfCommon=diff.sum() / den.sum(),
                        lo=lo,
                        hi=hi,
                    )
                )
    save("challenge", out)
    save("patterns", shapes)


if __name__ == "__main__":
    run()
