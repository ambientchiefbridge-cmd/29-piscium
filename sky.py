"""Confront the two calibrations of Hipparcos and Gaia with the proposed binary."""

from shared import *


def source(name):
    raw = (ROOT / "catalogs" / (name + ".tsv")).read_text(encoding="utf8")
    body = [s for s in raw.splitlines() if s.strip() and not s.startswith("#")]
    if len(body) != 4:
        raise ValueError("expected a single catalogue match " + name)
    return {
        a.strip(): b.strip()
        for a, b in zip(body[0].split("\t"), body[-1].split("\t"), strict=True)
    }


def run():
    a, b, h = map(source, ["PM19", "PMa", "HGCA"])
    if any(r["HIP"] != "145" for r in (a, b, h)):
        raise ValueError("HIP mismatch")
    if {a["GDR2"], b["GaiaEDR3"], h["Gaia"]} != {"2448177130188111232"}:
        raise ValueError("Gaia mismatch")
    rows = []
    for r, cat, db, stat, flag in [
        (a, 2019, "Hipparcos", "PMaH", "BinH"),
        (a, 2019, "DR2", "PMaG2", "BinG2"),
        (b, 2022, "Hipparcos", "snrPMaH2EG3a", "BinH2EG3a"),
        (b, 2022, "EDR3", "snrPMaH2EG3b", "BinH2EG3b"),
    ]:
        rows.append(
            dict(
                catalog="Kervella " + str(cat),
                epoch=db,
                snr=r[stat],
                flag=r[flag],
                dRA=r["PMaRA" + ("G" if stat == "PMaG2" else stat.split("PMa")[-1])],
                dDec=r["PMaDE" + ("G" if stat == "PMaG2" else stat.split("PMa")[-1])],
                chi2="",
                referenceChi2="",
            )
        )

    def vec(s):
        return np.array([float(h["pm" + k + s]) for k in ["RA", "DE"]])

    def cov(s, key):
        v = np.array([float(h["e_pm" + k + s]) for k in ["RA", "DE"]])
        rho = float(h[key])
        return np.outer(v, v) * np.array([[1, rho], [rho, 1]])

    for name, s, key in [
        ("Hipparcos", "hip", "pmRApmDEhip"),
        ("EDR3", "", "pmRApmDEcor"),
    ]:
        delta = vec(s) - vec("hg")
        # Central-epoch approximation, treating two motions as independent and retaining within-pair covariance.
        L = cov(s, key) + cov("hg", "pmRApmDEhg")
        chi = delta @ np.linalg.solve(L, delta)
        rows.append(
            dict(
                catalog="Brandt 2021",
                epoch=name,
                snr="",
                flag="",
                dRA=delta[0],
                dDec=delta[1],
                chi2=chi,
                referenceChi2=h["chi2"] if s == "" else "",
            )
        )
    save("sky", rows)


if __name__ == "__main__":
    run()
