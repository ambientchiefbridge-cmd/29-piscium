"""Optional literature screen. Retain IDs and tag summaries, keep text in an ignored cache."""

from pathlib import Path
import csv, requests, re, hashlib, json, time, difflib, html
from urllib.parse import quote
from collections import Counter

base = Path(__file__).resolve().parent
tmp = base / "refresh" / "screen"
patterns = {
    "target": r"224\s?926|29\s?(?:Psc|Piscium)|287153570|HR\s?9087|HIP\s?145\b",
    "field": r"\bmagnet\w*|\bnonmagnetic|zeeman|spectropolar|polarimet|champ magn",
    "oscillation": r"pulsat|oscillat|slowly puls|asteroseism|\bspb\b|\bg[ -]?modes?\b|non.radial|delta scuti",
    "time": r"periodi|p[eé]riod|variab|rotat|modulat|frequen|photometric variation",
    "radio": r"\bradio\b|gyrosynchro|VLA\b",
    "chem": r"peculiar|\bCP[124]?\b|he[l]*(?:ium)?[ -]?weak|helium.deficien|\bAp star|Bp star",
}


def tags(s):
    return ",".join(k for k, pat in patterns.items() if re.search(pat, s, re.I))


def norm(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


limited = set()


def fetch(url, params):
    f = tmp / (hashlib.sha256((url + str(params)).encode()).hexdigest() + ".json")
    host = url.split("/")[2]
    if not f.exists():
        if host in limited:
            return {}
        try:
            time.sleep(0.45)
            r = requests.get(url, params=params, timeout=9)
            if r.status_code == 429:
                print("rate limited", host, flush=True)
                limited.add(host)
                return {}
            r.raise_for_status()
            f.write_text(json.dumps(r.json()), encoding="utf8")
        except requests.RequestException:
            return {}
    if f.exists():
        return json.loads(f.read_text(encoding="utf8"))
    return {}


def oa(f):
    return fetch(
        "https://api.openalex.org/works",
        dict(
            filter=f,
            select="id,title,doi,abstract_inverted_index,publication_year",
            per_page=50,
        ),
    ).get("results", [])


def abstract(o):
    return " ".join(
        s
        for _, s in sorted(
            (i, s)
            for s, j in (o.get("abstract_inverted_index") or {}).items()
            for i in j
        )
    )


def run():
    tmp.mkdir(exist_ok=True, parents=True)
    with (base / "catalogs/refs.csv").open(encoding="utf8") as f:
        records = list(csv.DictReader(f))
    dois = [r["doi"].lower() for r in records if r["doi"]]
    store = {}
    for i in range(0, len(dois), 15):
        for o in oa("doi:" + "|".join(dois[i : i + 15])):
            store[(o["doi"] or "").lower().split("doi.org/")[-1]] = o
    print("DOI results", len(store), flush=True)
    out = []
    for j, r in enumerate(records):
        bib = r["bibcode"]
        doi = r["doi"].lower()
        o = store.get(doi, {})
        if not doi and r["title"]:
            opts = oa(
                "publication_year:"
                + bib[:4]
                + ",title.search:"
                + re.sub("[^A-Za-z0-9 ]", " ", r["title"])[:85]
            )
            for z in opts:
                if (
                    difflib.SequenceMatcher(
                        None, norm(z["title"] or ""), norm(r["title"])
                    ).ratio()
                    > 0.94
                ):
                    o = z
                    break
        txt = abstract(o)
        src = ("OpenAlex DOI" if doi else "OpenAlex title/year") if txt else ""
        if not txt and doi:
            text = (
                fetch("https://api.crossref.org/works/" + quote(doi, safe="/"), {})
                .get("message", {})
                .get("abstract", "")
            )
            txt = " ".join(re.sub("<[^>]*>", " ", html.unescape(text)).split())
            if txt:
                src = "Crossref DOI"
        (tmp / (str(j) + ".txt")).write_text(txt, encoding="utf8")
        out.append(
            dict(
                index=j,
                bibcode=bib,
                titleTags=tags(r["title"]),
                abstractSource=src or "unavailable",
                openalex=o.get("id", ""),
                abstractTags=tags(txt),
                abstractSHA256=hashlib.sha256(txt.encode()).hexdigest() if txt else "",
            )
        )
        if j % 40 == 0:
            print(j, Counter(a["abstractSource"] for a in out), flush=True)
        with (tmp / "screen.csv").open("w", encoding="utf8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=out[0].keys())
            writer.writeheader()
            writer.writerows(out)
    print(Counter(a["abstractSource"] for a in out))


if __name__ == "__main__":
    run()
