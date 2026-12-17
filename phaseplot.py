"""Observed minus calculated delays. No smoothing or interpolation through seasonal gaps."""

import csv
from pathlib import Path
from xml.etree import ElementTree as ET
from datetime import date

ROOT = Path(__file__).resolve().parent


def render(folder):
    def read(key):
        with (folder / (key + ".csv")).open(encoding="utf-8") as f:
            return list(csv.DictReader(f))

    dates = read("oc_dates")
    years = read("oc_years")
    eras = read("oc_eras")
    root = ET.Element(
        "svg",
        xmlns="http://www.w3.org/2000/svg",
        width="1200",
        height="982",
        viewBox="0 0 1200 982",
        role="img",
    )
    ET.SubElement(root, "title").text = "29 Piscium timing residuals, 2004–2026"
    ET.SubElement(
        root, "desc"
    ).text = "Both signals tend to arrive early in the oldest data and late in the newest data when the timing law is trained outside each test era. Annual scatter is large."

    def add(tag, **kw):
        return ET.SubElement(
            root,
            tag,
            {
                k.replace("_", "-"): str(round(v, 2) if isinstance(v, float) else v)
                for k, v in kw.items()
            },
        )

    navy = "#142e44"
    slate = "#476073"
    grid = "#d9e4eb"
    ink = ["#00766b", "#a64024"]

    def text(x, y, s, sz=15, c=navy, b=400, a="start"):
        add(
            "text",
            x=x,
            y=y,
            font_size=sz,
            fill=c,
            font_weight=b,
            text_anchor=a,
            font_family="Arial, sans-serif",
        ).text = s

    def line(x, y, z, u, c=grid, w=1):
        add("line", x1=x, y1=y, x2=z, y2=u, stroke=c, stroke_width=w)

    def dot(x, y, r, c, hollow=False, tip="", opacity=1):
        e = add(
            "circle",
            cx=x,
            cy=y,
            r=r,
            fill="white" if hollow else c,
            stroke=c,
            stroke_width=1.7,
            opacity=opacity,
        )
        if tip:
            ET.SubElement(e, "title").text = tip

    def interval(x, y, r, c, low, high):
        if not r["lo"]:
            return
        a, b = float(r["lo"]), float(r["hi"])
        line(x, y(max(low, a)), x, y(min(b, high)), c, 1.8)
        for i in [a, b]:
            if low <= i <= high:
                line(x - 4, y(i), x + 4, y(i), c, 1.8)
            else:
                end = low if i < low else high
                for sign in [-1, 1]:
                    line(
                        x,
                        y(end),
                        x + sign * 4,
                        y(end) + (6 if i > high else -6),
                        c,
                        1.6,
                    )

    add("rect", width=1200, height=982, fill="#f9fbfd", rx=10)
    text(
        34,
        43,
        "29 Piscium    /    Observed minus calculated arrival time",
        29,
        navy,
        700,
    )
    text(
        35,
        74,
        "Hours relative to the expected phase. Positive means late. Each delay is measured modulo one cycle.",
        18,
        slate,
    )
    X = lambda yr: 88 + (yr - 2004) * 46
    for k, wave in enumerate("AB"):
        y0 = 219 + k * 243
        y = lambda v: y0 - 14 * v
        text(
            35,
            y0 - 110,
            wave + "   /   " + ("12.10" if k == 0 else "11.79") + " hours",
            18,
            ink[k],
            700,
        )
        if k == 0:
            text(
                322,
                y0 - 110,
                "Full-baseline quadratic timing, profiles learned without the plotted year",
                16,
                slate,
            )
        for i in [-6, -3, 0, 3, 6]:
            line(88, y(i), 1146, y(i), "#7d94a4" if not i else grid)
            text(70, y(i) + 5, str(i), 14, slate, 400, "end")
        for yr in range(2004, 2027, 2):
            text(X(yr + 0.5), y0 + 107, str(yr), 14, slate, 400, "middle")
        for r in dates:
            if r["wave"] != wave:
                continue
            day = date.fromisoformat(r["epoch"])
            x = X(day.year + (day.timetuple().tm_yday - 1) / 365.25)
            dot(
                x,
                y(float(r["delayHours"])),
                2.35,
                "#8293a6",
                False,
                r["epoch"] + " " + r["sites"] + "  %.2f h" % float(r["delayHours"]),
                0.55,
            )
        for r in years:
            if r["wave"] != wave:
                continue
            x = X(int(r["epoch"]) + 0.5)
            v = float(r["delayHours"])
            interval(x, y, r, ink[k], -6, 6)
            hollow = int(r["dates"]) < 3 or float(r["amp"]) < 0.5
            dot(
                x,
                y(v),
                5.6,
                ink[k],
                hollow,
                r["epoch"] + "  %.2f h, " % v + r["dates"] + " dates",
            )
    text(
        36,
        606,
        "Gray dots show 139 fits by date and instrument on 137 dates. Colored points show annual fits. Open circles flag fewer than",
        15,
        slate,
    )
    text(
        36,
        628,
        "three dates or amplitude below half the template. Bars show 95% date resamples. Arrows mark ranges extending beyond the plot.",
        15,
        slate,
    )
    line(35, 648, 1160, 648, navy)
    text(35, 685, "Predicting an entire omitted era", 22, navy, 700)
    text(
        35,
        710,
        "Timing and profile refitted on the other five eras. Each pair uses a different training set.",
        16,
        slate,
    )
    for k in [0, 1]:
        dot(960 + 85 * k, 682, 6, ink[k])
        text(976 + 85 * k, 688, "AB"[k], 17, ink[k], 700)
    y = lambda v: 825 - v * 20
    for i in [-4, -2, 0, 2, 4]:
        line(88, y(i), 1146, y(i), "#7d94a4" if i == 0 else grid)
        text(70, y(i) + 5, str(i), 14, slate, 400, "end")
    for j, r in enumerate([r for r in eras if r["epoch"].endswith(" free")]):
        k = j % 2
        x = 175 + 176 * (j // 2) + (k - 0.5) * 58
        v = float(r["delayHours"])
        interval(x, y, r, ink[k], -4.5, 4.5)
        dot(x, y(v), 5.5, ink[k])
        text(x, y(float(r["hi"])) - 8, f"{v:+.2f}", 13, ink[k], 700, "middle")
        if not k:
            text(
                x + 29,
                937,
                r["epoch"].split()[0].replace("-", "–"),
                15,
                navy,
                600,
                "middle",
            )
    text(
        35,
        965,
        "Ranges condition on the selected clocks, templates and processing. No continuous cycle count is inferred across gaps.",
        15,
        slate,
    )
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


if __name__ == "__main__":
    (ROOT / "oc.svg").write_bytes(render(ROOT / "results"))
