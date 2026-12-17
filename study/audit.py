"""Cross-check exposure identities, spectral series and the wavelength frame before inference."""

from panels import *


def run():
    d, t, g, x, lam, group = load()
    obslist = read("observations")
    assert len(obslist) == len(set(r["id"] for r in obslist)) == 312
    assert len(np.unique(d)) == 137 and not set(d[g == 2]) & set(d[g < 2])
    assert np.all(np.isfinite(x)) and x.shape == (312, 63, 401)
    assert np.array_equal(d, [r["night"] for r in obslist])
    np.testing.assert_allclose(
        t, [float(r["btjd"]) for r in obslist], rtol=0, atol=1e-9
    )
    assert [r["instrument"] for r in obslist] == [
        ["HARPS", "FEROS", "ESPRESSO"][j] for j in g
    ]
    h = read("headers")
    assert len(h) == 272 and all(
        row["system"] == "BARYCENT" and row["ucd"] == "em.wl;obs.atmos" for row in h
    )
    assert [row["id"] for row in h] == [row["id"] for row in obslist[:272]]
    assert [
        row["id"]
        for row in read("sources71") + read("sourcesrepeat")
        if row["kind"] == "star"
    ] == [row["id"] for row in obslist[272:]]
    assert min(float(r["static"]) for r in read("alignment")) > 0.94
    # A vacuum/air confusion would shift all lines by over 80 km/s. Find the peak of the cross-correlation, independently for each exposure.
    v = V[USE]
    ref = np.median(x[g == 0, :6, :], axis=0)[:, USE]
    ref -= ref.mean(1)[:, None]
    scores = []
    grid = np.arange(-95, 96)
    for lag in grid:
        y = x[:, :6, 200 + v.astype(int) + lag]
        y -= y.mean(2, keepdims=True)
        scores.append(
            np.median(
                (y * ref).sum(2)
                / np.linalg.norm(ref, axis=1)
                / np.linalg.norm(y, axis=2),
                axis=1,
            )
        )
    y = np.array(scores)
    out = []
    for j, r in enumerate(obslist):
        lag = grid[y[:, j].argmax()]
        out.append(
            dict(
                id=r["id"],
                night=d[j],
                instrument=r["instrument"],
                lag=lag,
                correlation=y[:, j].max(),
                zero=y[95, j],
            )
        )
        if abs(lag) > 15 or y[:, j].max() < 0.8:
            raise ValueError((r["id"], lag, y[:, j].max()))
    save("registration", out)


if __name__ == "__main__":
    run()
