"""Optional extraction of a narrow clock audit from the 312 hashed ESO products.
Run python clockaudit.py PATH_TO_FITS_DIRECTORY [MORE_DIRECTORIES...] in the study root.
"""

from pathlib import Path
import numpy as np, subprocess, shutil, sys, csv, hashlib, io, re
from astropy.io import fits
from astropy.utils import iers
from astropy.time import Time
from astropy.coordinates import EarthLocation, SkyCoord, AltAz
from astropy import units as u

iers.conf.auto_download = False
iers.conf.auto_max_age = None


def header(path, sha):
    with path.open("rb", buffering=0) as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != sha:
            raise ValueError(str(path))
        f.seek(0)
        if f.read(2) == b"\x1f\x9d":
            f.seek(0)
            exe = shutil.which("gzip") or r"C:\Program Files\Git\usr\bin\gzip.exe"
            # Only the primary FITS header is needed. Stream Unix-compress through gzip.
            with subprocess.Popen(
                [exe, "-cd"], stdin=f, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL
            ) as proc:
                try:
                    return fits.Header.fromfile(
                        proc.stdout, sep="", endcard=True, padding=True
                    )
                finally:
                    proc.stdout.close()
                    if proc.poll() is None:
                        proc.terminate()
    return fits.getheader(path, 0)


def extract(dirs):
    with Path("study/observations.csv").open(encoding="utf8") as f:
        obs = list(csv.DictReader(f))
    out = []
    for r in obs:
        tag = r["id"].replace(":", "_") + ".fits"
        path = next(p / tag for p in dirs if (p / tag).is_file())
        h = header(path, r["sha256"])
        tel = next(
            k[:-6] for k in h if k.startswith("ESO TEL") and k.endswith("GEOLON")
        )
        prov = str(h.get("PROV1", r["id"]))
        dt = re.search(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d{3}", prov)
        out.append(
            dict(
                index=r["index"],
                id=r["id"],
                start=h["DATE-OBS"],
                mjd=h["MJD-OBS"],
                exposure=h["EXPTIME"],
                end=h.get("MJD-END", ""),
                lon=h[tel + "GEOLON"],
                lat=h[tel + "GEOLAT"],
                elev=h[tel + "GEOELEV"],
                sidereal=h.get("LST", ""),
                airmass=h.get(tel + "AIRM START", ""),
                provenance=dt[0] if dt else "",
                pipelineBJD=h.get("ESO DRS BJD", ""),
            )
        )
        if len(out) % 50 == 0:
            print(len(out), flush=True)
    return out


def compute(rows):
    def col(k):
        return np.array([float(r[k]) if r[k] != "" else np.nan for r in rows])

    sky = SkyCoord(0.456029 * u.deg, -3.027506 * u.deg, frame="icrs")
    site = EarthLocation.from_geodetic(
        col("lon") * u.deg, col("lat") * u.deg, col("elev") * u.m
    )
    start = Time([r["start"] for r in rows], format="isot", scale="utc", location=site)
    middle = start + col("exposure") * 0.5 * u.s
    bjd = middle.tdb + middle.light_travel_time(
        sky, kind="barycentric", ephemeris="builtin"
    )
    am = sky.transform_to(AltAz(obstime=start, location=site)).secz.value
    for j, r in enumerate(rows):
        r.update(
            recomputedBTJD=(bjd.jd1[j] - 2457000) + bjd.jd2[j],
            calculatedLST=start[j].sidereal_time("apparent").hour * 3600,
            calculatedAirmass=am[j],
        )
    return rows


if __name__ == "__main__":
    rows = compute(extract(list(map(Path, sys.argv[1:]))))
    Path("refresh").mkdir(exist_ok=True)
    with Path("refresh/header_times.csv").open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
