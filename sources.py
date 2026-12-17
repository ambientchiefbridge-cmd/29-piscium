"""Optional online queries for the literature audit, separate from offline replay."""

from urllib.parse import urlencode
from pathlib import Path
import requests, concurrent.futures as cf
import csv, hashlib, io, base64

cats = {
    "HGCA": "J/ApJS/254/42",
    "PMa": "J/A+A/657/A7/tablea1",
    "PM19": "J/A+A/623/A72",
    "SPBtab": "J/ApJS/268/16/table1",
    "SPBcat": "J/ApJS/268/16/table2",
    "SPB": "J/ApJS/268/16",
    "TESSB": "J/ApJ/924/117",
    "TESSv": "J/MNRAS/510/5743",
    "Wang": "J/A+A/686/A164",
    "CP": "J/MNRAS/487/5922",
    "He": "J/MNRAS/468/2745",
    "adaptive": "J/AJ/133/545",
    "Hip": "I/239/hip_main",
    "Gaia": "I/355/gaiadr3",
    "binaries": "B/sb9",
    "Bstars": "J/MNRAS/485/3457",
    "CPstars": "J/A+A/642/A101",
    "STEREO": "J/MNRAS/420/757",
    "TESSbe": "J/ApJ/921/5",
}
jobs = {
    k: "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
    + urlencode(
        {
            "-source": v,
            "-c": "0.45603 -3.02751",
            "-c.rs": "45" if k != "Gaia" else "5",
            "-out.all": 1,
            "-out.max": "50",
        }
    )
    for k, v in cats.items()
}
query = "select ref.bibcode,ref.title,ref.doi from ident join has_ref on ident.oidref=has_ref.oidref join ref on has_ref.oidbibref=ref.oidbib where ident.id='HD 224926'"
jobs["refs"] = "https://simbad.harvard.edu/simbad/sim-tap/sync?" + urlencode(
    dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)
)
jobs["ads"] = "https://ui.adsabs.harvard.edu/search?" + urlencode(
    dict(q='object:"HD 224926"', sort="date desc")
)


def get(t):
    k, url = t
    try:
        r = requests.get(url, timeout=22)
        print(k, r.status_code, len(r.content), flush=True)
        if r.ok and k != "ads":
            p = Path("refresh") / (k + (".csv" if k == "refs" else ".tsv"))
            p.write_bytes(r.content)
    except Exception as e:
        print(k, str(e)[:100])


def check_spb():
    url = "https://api.github.com/repos/Mathijs-Vanrespaille/DeSmedt_2026/git/blobs/"
    with (
        Path("catalogs/spb_audit.csv").open() as snapshot,
        Path("refresh/spb_audit.csv").open("w", newline="") as out,
    ):
        writer = csv.writer(out)
        writer.writerow(["file", "git_blob", "rows", "TIC287153570"])
        for item in csv.DictReader(snapshot):
            name = item["file"]
            try:
                r = requests.get(url + item["git_blob"], timeout=20)
                r.raise_for_status()
                buf = base64.b64decode(r.json()["content"])
                blob = hashlib.sha1(f"blob {len(buf)}\0".encode() + buf).hexdigest()
                if blob != item["git_blob"]:
                    raise ValueError(name + " incorrect Git hash")
                data = list(csv.DictReader(io.StringIO(buf.decode("utf-8-sig"))))
                hits = sum(
                    row["TIC"].strip().removeprefix("TIC").strip() == "287153570"
                    for row in data
                )
                writer.writerow([name, blob, len(data), hits])
                print(name, blob, len(data), hits)
            except requests.RequestException as err:
                print("Could not retrieve", name, str(err)[:100])


if __name__ == "__main__":
    Path("refresh").mkdir(exist_ok=True)
    check_spb()
    with cf.ThreadPoolExecutor(4) as pool:
        list(pool.map(get, jobs.items()))
