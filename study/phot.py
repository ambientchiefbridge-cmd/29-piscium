"""Simultaneous TESS fits to spectral aliases. Slow reference frequencies are nuisance terms only."""

from core import *


def wrap(x):
    return (x + 0.5) % 1 - 0.5


def phase(c):
    return np.arctan2(c[..., 1], c[..., 0]) / (2 * np.pi)


def parts(src, order, s):
    with np.load(D / "light.npz") as a:
        t, y = a[src + str(s)]
    after = np.arange(len(t)) > np.diff(t).argmax()
    H = np.column_stack(
        [
            k * ((t - t.mean()) / 12) ** j
            for k in [after, ~after]
            for j in range(order + 1)
        ]
    )
    r = next(
        q
        for q in read("low_input")
        if q["source"] == src
        and int(q["sector"]) == s
        and int(q["order"]) == order
        and q["model"] == "base"
    )
    slow = [(float(r["low" + str(i)]), 0.0) for i in [1, 2, 3]]
    return t + 2450, y, H, slow


from panels import law


def run():
    out = []
    blocks = []
    terms = [law(tag)[1] for tag in ("free", "alias 0 1", "alias 0 -1")]
    for source in ["own", "SAP"]:
        for order in (3, 1, 5):
            for mode in ("standard", "slow harmonics"):
                for sector in (42, 70):
                    t, y, H, slow = parts(source, order, sector)
                    others = slow + [law()[0]]
                    if mode == "slow harmonics":
                        others = others + [(2 * f, 0.0) for f, q in slow[1:]]
                    # Free primary and two competing B aliases in each sector. All phases and amplitudes of the competitors may change.
                    bases = np.c_[H, design(t, others)]
                    termsX = design(t, terms)
                    both = np.c_[bases, termsX]
                    c = np.linalg.lstsq(both, y, rcond=None)[0][-6:].reshape(3, 2)
                    if sector == 42:
                        saved = c
                        continue
                    for j, tag in enumerate(["standard", "fast", "slow"]):
                        U = termsX[:, 2 * j : 2 * j + 2]
                        K = np.c_[bases, np.delete(termsX, [2 * j, 2 * j + 1], axis=1)]
                        Q = np.linalg.qr(K)[0]
                        residual = y - Q @ (Q.T @ y)
                        target = U - Q @ (Q.T @ U)
                        pred = target @ saved[j]
                        gain = (pred @ (2 * residual - pred)) / (residual @ residual)
                        out.append(
                            dict(
                                source=source,
                                order=order,
                                mode=mode,
                                trial=tag,
                                amp42=np.linalg.norm(saved[j]),
                                amp70=np.linalg.norm(c[j]),
                                phaseGap=wrap(phase(c[j]) - phase(saved[j])),
                                gain=gain,
                            )
                        )
                        # At each width, vary the segmentation origin. The rank compares the transferred matched amplitude
                        # to block sign changes under a zero-signal null. Residual correlation across blocks can bias it.
                        if tag == "standard":
                            for width in [0.75, 1.5, 2.5, 4]:
                                for off in [0, 0.25, 0.5, 0.75]:
                                    _, b = np.unique(
                                        np.floor((t - t.min()) / width + off),
                                        return_inverse=True,
                                    )
                                    val = np.bincount(b, weights=pred * residual)
                                    n = len(val)
                                    if n <= 15:
                                        signs = 1 - 2 * (
                                            (np.arange(2**n)[:, None] >> np.arange(n))
                                            & 1
                                        )
                                    else:
                                        signs = np.random.default_rng(803 + n).choice(
                                            [-1, 1], size=(20000, n)
                                        )
                                        signs[0] = 1
                                    rank = sum(signs @ val >= val.sum() - 1e-9)
                                    blocks.append(
                                        dict(
                                            source=source,
                                            order=order,
                                            mode=mode,
                                            days=width,
                                            offset=off,
                                            n=n,
                                            total=len(signs),
                                            rank=rank,
                                            fraction=rank / len(signs),
                                        )
                                    )
    save("photometry", out)
    save("phot_blocks", blocks)


if __name__ == "__main__":
    run()
