"""Variable projection for line-profile harmonics. Epoch BJD TDB 2457000."""

from core import *

# 12-hour, secondary, and two candidate parents. Last coordinates measured in 1e-9 cycles per day squared here only.
seeds = np.array([[1.983308, 33], [2.035931, 22], [0.918077, -11], [1.065315, 0.0]])


def initial(i=0, j=0):
    b = seeds.copy()
    b[0, 0] += SID * i
    b[1, 0] += SID * j
    b[:, 1] *= 1e-9
    return b


def train(t, g, X, w, start, rule="free", span=10):
    V = np.array(start, dtype=float)
    n = len(V)
    M = np.eye(2 * n)
    if rule == "sum":
        assert n >= 4
        # jointly fit the primary and one slow signal. Derive the other from the difference.
        M = M[:, :6]
        M[6:] = M[:2] - M[4:6]
        V[3] = V[0] - V[2]
    if rule == "steady":
        M = M[:, ::2]
        V[:, 1] = 0.0
    if rule == "primary":
        M = M[:, [0, 1, *list(range(2, 2 * n, 2))]]
        V[1:, 1] = 0.0
    if rule == "both":
        M = M[:, [0, 1, 2, 3, *list(range(4, 2 * n, 2))]]
        V[2:, 1] = 0.0
    if rule == "equal":
        M[3, :] = M[1, :]
        M = np.delete(M, 3, axis=1)
        V[1, 1] = V[0, 1]
    if rule == "tied":
        M[3, :] = (V[1, 0] / V[0, 0]) * M[1, :]
        M = np.delete(M, 3, axis=1)
        V[1, 1] = V[0, 1] * V[1, 0] / V[0, 0]
    if rule == "secondary":
        M = M[:, [0, 2, 3, *list(range(4, 2 * n, 2))]]
        V[0, 1] = 0.0
    S = M * np.tile([1.0e-5, 5.0e-9], n)[:, None]

    def unpack(a):
        return V + (S @ a).reshape(n, 2)

    O = obs(g)
    den = np.sum(w[:, None] * remove(O, X, w) ** 2)

    def fun(a):
        terms = unpack(a)
        H = design(t, terms)
        Z = np.c_[O, H]
        C = reg(Z, X, w)
        res = X - Z @ C
        wr = res * w[:, None]
        scaled = wr @ C[len(O.T) :].T
        dy = H[:, 1::2] * scaled[:, ::2] - H[:, ::2] * scaled[:, 1::2]
        J = np.stack([t @ dy, (0.5 * t * t) @ dy], -1).ravel()
        return (res * wr).sum() / den, (-4 * np.pi / den) * (J @ S)

    bounds = [(-span, span) if (r[::2] != 0).any() else (-18, 18) for r in S.T]
    result = minimize(
        fun,
        np.zeros(S.shape[1]),
        method="L-BFGS-B",
        jac=True,
        bounds=bounds,
        options=dict(maxiter=100, gtol=2e-8, ftol=1e-11),
    )
    return unpack(result.x), 1 - result.fun
