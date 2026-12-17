"""Optional screening of front matter from public ADS scans when indexed abstracts are missing."""

import screen as sc
from pathlib import Path
import csv, hashlib, requests, re, time, pymupdf
from urllib.parse import quote


def run():
    tmp = sc.tmp
    refs = list(csv.DictReader((sc.base / "catalogs/refs.csv").open(encoding="utf8")))
    checks = list(csv.DictReader((tmp / "screen.csv").open(encoding="utf8")))
    stop = False
    for j, r in enumerate(refs):
        if j < len(checks) and checks[j]["abstractSource"] != "unavailable":
            continue
        if "yCat" in r["bibcode"]:
            continue
        slug = quote(r["bibcode"], safe="")
        path = tmp / (str(j) + "_scan.pdf")
        if not path.exists() and not stop:
            try:
                time.sleep(0.6)
                with requests.get(
                    "https://articles.adsabs.harvard.edu/pdf/" + slug,
                    stream=True,
                    timeout=8,
                ) as res:
                    if res.status_code == 429:
                        stop = True
                        continue
                    if res.ok and int(res.headers.get("Content-Length", 0)) < 8000000:
                        blob = res.raw.read(8000001, decode_content=True)
                        if blob.startswith(b"%PDF-") and len(blob) <= 8000000:
                            path.write_bytes(blob)
            except requests.RequestException:
                pass
        if j % 20 == 0:
            print(j, flush=True)
        if path.exists():
            with pymupdf.open(path) as pdf:
                # Extract only the opening portion of the article. A first-page match is a lead.
                text = " ".join(pdf[0].get_text().split())
                if len(text) > 300:
                    (tmp / (str(j) + "_opening.txt")).write_text(
                        text[:4200], encoding="utf8"
                    )
    print(
        "scans",
        len(list(tmp.glob("*_scan.pdf"))),
        "opening pages",
        len(list(tmp.glob("*_opening.txt"))),
    )


def semantic():
    tmp = sc.tmp
    with (sc.base / "catalogs/refs.csv").open(encoding="utf8") as f:
        r = list(csv.DictReader(f))
    with (tmp / "screen.csv").open() as f:
        ids = {
            int(x["index"]): "DOI:" + r[int(x["index"])]["doi"]
            for x in csv.DictReader(f)
            if x["abstractSource"] == "unavailable" and r[int(x["index"])]["doi"]
        }
    if not ids:
        return
    resp = requests.post(
        "https://api.semanticscholar.org/graph/v1/paper/batch?fields=title,abstract,externalIds",
        json={"ids": list(ids.values())},
        timeout=30,
    )
    resp.raise_for_status()
    for j, row in zip(ids.keys(), resp.json(), strict=True):
        if (
            row
            and row.get("abstract")
            and row.get("externalIds", {}).get("DOI", "").lower() == r[j]["doi"].lower()
        ):
            (tmp / (str(j) + "_sem.txt")).write_text(row["abstract"], encoding="utf8")


def ocr():
    tmp = sc.tmp
    for path in tmp.glob("*_scan.pdf"):
        out = tmp / (path.name.split("_")[0] + "_ocr.txt")
        if out.exists() or out.with_name(out.name.replace("_ocr", "_opening")).exists():
            continue
        if not (tmp.parent / "eng.traineddata").exists():
            continue
        with pymupdf.open(path) as pdf:
            p = pdf[0]
            text = " ".join(
                p.get_text(
                    textpage=p.get_textpage_ocr(
                        tessdata=str(tmp.parent), dpi=180, language="eng", full=True
                    )
                ).split()
            )
            if len(text) > 300:
                out.write_text(text[:4200], encoding="utf8")


def collect():
    tmp = sc.tmp
    with (tmp / "screen.csv").open() as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        j = row["index"]
        # Reapply topic tags to the indexed text when vocabulary is refined.
        original = tmp / (j + ".txt")
        if original.exists():
            row["abstractTags"] = sc.tags(original.read_text(encoding="utf8"))
        path = tmp / (j + "_sem.txt")
        if path.exists() and row["abstractSource"] == "unavailable":
            txt = path.read_text(encoding="utf8")
            row.update(
                abstractSource="Semantic Scholar DOI",
                abstractTags=sc.tags(txt),
                abstractSHA256=hashlib.sha256(txt.encode()).hexdigest(),
            )
        if j == "208" and row["abstractSource"] == "unavailable":
            # Springer exposes this abstract in public article metadata.
            from html.parser import HTMLParser

            class Metadata(HTMLParser):
                def handle_starttag(self, tag, attrs):
                    a = dict(attrs)
                    if (
                        tag == "meta"
                        and a.get("name", "").lower()
                        in [
                            "dc.description",
                            "citation_abstract",
                            "dcterms.abstract",
                            "description",
                        ]
                        and a.get("content")
                    ):
                        self.opts.append(a["content"])

            path = tmp / "208_meta.txt"
            if not path.exists():
                resp = requests.get(
                    "https://doi.org/10.1134/S1063773712110035", timeout=15
                )
                if resp.ok:
                    parser = Metadata()
                    parser.opts = []
                    parser.feed(resp.content.decode("utf8", errors="ignore"))
                    path.write_text(max(parser.opts + [""], key=len), encoding="utf8")
            if path.exists():
                txt = path.read_text(encoding="utf8")
                if txt.startswith("The sample of 37 485 suspected OB stars"):
                    row.update(
                        abstractSource="Springer DOI",
                        abstractSHA256=hashlib.sha256(txt.encode()).hexdigest(),
                        abstractTags=sc.tags(txt),
                    )
        row.update(frontPage="", pageTags="", scanHash="")
        for k in ["opening", "ocr"]:
            path = tmp / (j + "_" + k + ".txt")
            if path.exists():
                row.update(
                    frontPage=k,
                    pageTags=sc.tags(path.read_text(encoding="utf8")),
                    scanHash=hashlib.sha256(
                        (tmp / (j + "_scan.pdf")).read_bytes()
                    ).hexdigest(),
                )
    with (tmp / "combined.csv").open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    print(
        "abstracts",
        sum(r["abstractSource"] != "unavailable" for r in rows),
        "additional openings",
        sum(
            r["abstractSource"] == "unavailable" and bool(r["frontPage"]) for r in rows
        ),
    )


if __name__ == "__main__":
    semantic()
    run()
    ocr()
    collect()
