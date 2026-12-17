"""Fail on raw large blobs, missing LFS materialization or tracked temporary products."""

from pathlib import Path
import hashlib, subprocess

ROOT = Path(__file__).resolve().parent


def validate(name, size):
    path = Path(name)
    if size > 5_000_000:
        raise ValueError("large Git blob " + name)
    if (
        any(k in path.parts for k in ("__pycache__", ".venv", ".ruff_cache", "refresh"))
        or path.name in ("south.npz", "additional.npz")
        or path.suffix.lower() in (".pyc", ".pyo", ".fits", ".zip", ".url")
        or ".fits." in path.name
    ):
        raise ValueError("unexpected product " + name)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def check():
    if Path(git("rev-parse", "--show-toplevel").decode().strip()).resolve() != ROOT:
        raise ValueError("expected independent repository")
    paths = git("ls-files", "-z").decode().split("\0")[:-1]
    required = {"study/" + n + ".npz" for n in ["short", "light", "release"]}
    if not required.issubset(paths):
        raise ValueError("missing LFS inputs")
    objects = subprocess.check_output(
        ["git", "cat-file", "--batch-check=%(objectsize)"],
        cwd=ROOT,
        input="".join(":" + s + "\n" for s in paths).encode(),
    ).splitlines()
    count = 0
    for name, sz in zip(paths, objects, strict=True):
        validate(name, int(sz))
        if name.endswith(".npz"):
            h = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
            expect = [
                "version https://git-lfs.github.com/spec/v1",
                "oid sha256:" + h,
                "size " + str((ROOT / name).stat().st_size),
            ]
            if git("show", ":" + name).decode().splitlines() != expect:
                raise ValueError("check LFS pointer and working file " + name)
            count += 1
    print(
        len(paths),
        "tracked files,",
        count,
        "verified LFS pointers. Largest indexed blob",
        max(map(int, objects)),
        "bytes.",
    )


if __name__ == "__main__":
    check()
