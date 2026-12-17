"""Create an offline report with the calibrated model profiles, timing fits and per-window tests."""

from core import read, D
import json

shapes = {}
for r in read("patterns"):
    shapes.setdefault(r["term"] + r["kind"], []).append(
        [
            round(float(r[k]) * 1000000, 2)
            for k in ("predReal", "predImag", "testReal", "testImag")
        ]
    )
tests = [
    dict(
        group=r["group"],
        wave=float(r["line"]),
        a=round(100 * float(r["onlyA"]), 2),
        b=round(100 * float(r["free"]), 2),
    )
    for r in read("line_tests")
    if r["filter"] == "14"
]
ranges = [r for r in read("ranges") if r["width"] == "14" and r["param"] == "last"]
cfg = dict(shapes=shapes, tests=tests, ranges=ranges)
html = (
    (D / "page.template")
    .read_text(encoding="utf-8-sig")
    .replace("@DATA@", json.dumps(cfg, separators=(",", ":"), allow_nan=False))
)
(D / "29-Piscium.html").write_text(html, encoding="utf8", newline="\n")
