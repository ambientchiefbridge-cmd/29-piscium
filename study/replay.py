"""Offline reproduction in a new temporary directory."""

from pathlib import Path
import hashlib, csv, shutil, subprocess, sys, tempfile, os, math

ROOT = Path(__file__).resolve().parent
tables = "registration area area_error selection transfer line_tests site_dates timings phases wings wings_dates shear mean_line eras era_dates ranges photometry phot_blocks recent challenge patterns".split()


def equal(k, a, b):
    if a == b:
        return True
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    tol = (
        1e-12
        if k.endswith("q")
        or k in ("rate", "q", "staticSS")
        or k.endswith("SS")
        or "h " in k
        else 2e-8
        if k in ("Af", "Bf", "Cf", "Df", "f0", "second", "frequency", "close")
        else 2e-6
    )
    return math.isclose(x, y, abs_tol=tol, rel_tol=1e-7)


def check():
    for s in (ROOT / "SHA256SUMS").read_text(encoding="utf8").splitlines():
        wanted, name = s.split("  ", 1)
        if wanted != hashlib.sha256((ROOT / name).read_bytes()).hexdigest():
            raise ValueError("SHA256 " + name)
    print("Checksums verified")
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)
        outputs = [k + ".csv" for k in tables]
        for f in ROOT.iterdir():
            if f.is_file() and f.name not in outputs and f.suffix != ".html":
                shutil.copy2(f, path / f.name)
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        subprocess.run([sys.executable, "run.py"], cwd=path, check=True, env=env)
        for name in outputs:
            with (
                (ROOT / name).open(encoding="utf8") as a,
                (path / name).open(encoding="utf8") as b,
            ):
                base, rep = csv.DictReader(a), csv.DictReader(b)
                if base.fieldnames != rep.fieldnames:
                    raise ValueError(name + " columns")
                for i, (u, v) in enumerate(zip(base, rep, strict=True)):
                    for k, x in u.items():
                        if not equal(k, x, v[k]):
                            raise ValueError((name, i, k, x, v[k]))
        if (ROOT / "29-Piscium.html").read_bytes() != (
            path / "29-Piscium.html"
        ).read_bytes():
            raise ValueError("Report differs")
        print("Verified", len(outputs), "recalculated tables and byte-identical report")


if __name__ == "__main__":
    check()
