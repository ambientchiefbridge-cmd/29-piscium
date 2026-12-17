"""Build the photometric and duplicate-exposure controls using the previous releases."""

from pathlib import Path
import sys, numpy as np

D = Path(__file__).resolve().parent


def run(prev15, prev16):
    sys.path.insert(0, str(prev15))
    from profiles import calibrate

    rr, _, z = calibrate(18)
    np.savez_compressed(
        D / "short.npz",
        x=z[:, :6, 100:501].astype("f4"),
        t=[float(r["btjd"]) for r in rr],
        d=[r["night"] for r in rr],
    )
    with np.load(prev16 / "spectra.npz") as data:
        np.savez_compressed(
            D / "light.npz",
            **{k: data[k] for k in ["own42", "own70", "SAP42", "SAP70"]},
        )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
