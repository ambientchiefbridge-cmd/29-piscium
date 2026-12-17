"""Verify input hashes, then recreate all new CSV tables offline without copying expected outputs."""

import csv, hashlib, math, os, shutil, subprocess, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TASKS = "cycles acceleration lighttest parents twins widths sky oc".split()
TABLES = "broad marginal motion motion_eras parent_peaks parents preblocks pretransfer product product_blocks slow twins velocities velocity widths sky oc_dates oc_years oc_eras clock".split()


def verify(folder):
    files = set()
    for line in (folder / "SHA256SUMS").read_text(encoding="utf-8-sig").splitlines():
        sha, name = line.split("  ", 1)
        if name in files or not (folder / name).resolve().is_relative_to(
            folder.resolve()
        ):
            raise ValueError("bad manifest path " + name)
        if hashlib.sha256((folder / name).read_bytes()).hexdigest() != sha:
            raise ValueError("SHA256 " + name + " (check Git LFS)")
        files.add(name)
    return files


def equal(key, x, y):
    if x is None or y is None:
        return False
    try:
        a, b = float(x), float(y)
    except ValueError:
        return x == y
    if not math.isfinite(a) or not math.isfinite(b):
        return False
    if key in {
        "n",
        "rank",
        "first",
        "last",
        "grid",
        "degree",
        "sector",
        "trainDates",
        "nights",
        "mapsA",
        "mapsB",
        "harmonics",
        "starts",
        "alias",
        "edgeCount",
    }:
        return x == y
    if key.endswith("q") or key == "qgrid":
        return abs(a - b) < 2e-12
    if key in {
        "Af",
        "Bf",
        "Cf",
        "Df",
        "A",
        "f",
        "fgrid",
        "rate",
        "sum",
        "diff",
        "sumMinusA",
    } or key.startswith("freq"):
        return abs(a - b) < 2e-7
    return math.isclose(a, b, rel_tol=1e-5, abs_tol=1e-5)


def compare(a, b):
    with (
        a.open(encoding="utf-8-sig", newline="") as f,
        b.open(encoding="utf-8-sig", newline="") as g,
    ):
        x, y = csv.DictReader(f), csv.DictReader(g)
        if (
            not x.fieldnames
            or x.fieldnames != y.fieldnames
            or len(set(x.fieldnames)) != len(x.fieldnames)
        ):
            raise ValueError(a.name + " columns")
        n = 0
        for n, (u, v) in enumerate(zip(x, y, strict=True), 1):
            if None in u or None in v:
                raise ValueError(a.name + " row length")
            for key in u:
                if not equal(key, u[key], v[key]):
                    raise ValueError((a.name, n, key, u[key], v[key]))
        if not n:
            raise ValueError("empty " + a.name)
        return n


def replay():
    # Reverse the single path substitution needed for Windows checkout before verifying the original manifest.
    original = (
        (ROOT / "study" / "SHA256SUMS")
        .read_bytes()
        .replace(b"  extract_short.py", b"  aux.py")
    )
    if (
        hashlib.sha256(original).hexdigest()
        != "3d4236d63ec327534b4dea039f7c93910adc287efc2043cdbf288cb0795ea557"
    ):
        raise ValueError("Study 17 inventory changed")
    early = verify(ROOT / "study")
    if not {"release.npz", "short.npz", "light.npz"} <= early:
        raise ValueError("missing inputs")
    expected = {k + ".csv" for k in TABLES}
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        (work / "study").mkdir()
        for name in early:
            shutil.copyfile(ROOT / "study" / name, work / "study" / name)
        (work / "catalogs").mkdir()
        for name in verify(ROOT / "catalogs"):
            shutil.copyfile(ROOT / "catalogs" / name, work / "catalogs" / name)
        for k in TASKS + ["shared"]:
            shutil.copyfile(ROOT / (k + ".py"), work / (k + ".py"))
        env = dict(
            os.environ,
            RESULTS=str(work / "results"),
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        for name in TASKS:
            print("Running", name, flush=True)
            subprocess.run(
                [sys.executable, name + ".py"], check=True, cwd=work, env=env
            )
        for path in [ROOT, work]:
            if {a.name for a in (path / "results").glob("*.csv")} != expected:
                raise ValueError("table inventory " + str(path))
        n = sum(
            compare(ROOT / "results" / k, work / "results" / k)
            for k in sorted(expected)
        )
        print(
            "Verified",
            len(early),
            "snapshot files,",
            len(expected),
            "recalculated tables,",
            n,
            "rows.",
        )


if __name__ == "__main__":
    replay()
