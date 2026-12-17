"""Build a static data graphic from the date means. No plotting dependency."""

import csv
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent


def render(directory):
    def rows(name):
        with (directory / (name + ".csv")).open(encoding="utf8") as f:
            return list(csv.DictReader(f))

    dates = rows("velocities")
    rvs = rows("velocity")
    root = ET.Element(
        "svg",
        xmlns="http://www.w3.org/2000/svg",
        width="1050",
        height="450",
        viewBox="0 0 1050 450",
        role="img",
    )
    ET.SubElement(
        root, "title"
    ).text = "Observed relative radial velocities and the required common acceleration"
    ET.SubElement(
        root, "desc"
    ).text = "Within each instrument the observed velocities stay close to zero while the proposed common acceleration predicts a steep drop."

    def item(tag, **attrs):
        return ET.SubElement(
            root, tag, {k.replace("_", "-"): str(v) for k, v in attrs.items()}
        )

    def label(x, y, s, size=14, color="#163247", weight=400, anchor="start"):
        item(
            "text",
            x=x,
            y=y,
            font_size=size,
            fill=color,
            font_weight=weight,
            font_family="Arial, sans-serif",
            text_anchor=anchor,
        ).text = s

    item("rect", width=1050, height=450, fill="#f9fbfd", rx=12)
    label(35, 40, "Can one acceleration explain both clocks?", 25, weight=700)
    label(
        35,
        69,
        "Relative line velocity (km/s)   •   mean per instrument per date   •   zero set separately in each panel",
        16,
    )
    color = "#00766b"
    model = "#bb4b31"
    for k, inst in enumerate(["HARPS", "FEROS", "ESPRESSO"]):
        x0 = 70 + k * 328
        rec = [a for a in dates if a["instrument"] == inst]
        tm = [float(a["btjd"]) for a in rec]
        mid = (min(tm) + max(tm)) / 2
        X = lambda t: x0 + 275 * (t - min(tm)) / (max(tm) - min(tm))
        Y = lambda v: 230 - v * 5.25
        slope = float(rvs[0]["required"]) / 365.25
        velocities = [float(a["rv"]) for a in rec]
        zero = sum(velocities) / len(rec)
        label(x0, 107, inst + "   /   " + str(len(rec)) + " dates", 16, weight=700)
        for v in [20, 10, 0, -10, -20]:
            item(
                "line",
                x1=x0,
                x2=x0 + 275,
                y1=Y(v),
                y2=Y(v),
                stroke="#a1b2c1" if v == 0 else "#d8e3eb",
            )
            label(x0 - 9, Y(v) + 5, str(v), 13, anchor="end")
        item(
            "line",
            x1=x0,
            x2=x0 + 275,
            y1=round(Y(slope * (min(tm) - mid)), 2),
            y2=round(Y(slope * (max(tm) - mid)), 2),
            stroke=model,
            stroke_width=2.6,
            stroke_dasharray="7 4",
        )
        for a, t, v in zip(rec, tm, velocities):
            point = item(
                "circle",
                cx=round(X(t), 2),
                cy=round(Y(v - zero), 2),
                r=3.4,
                fill=color,
                opacity=0.78,
            )
            ET.SubElement(
                point, "title"
            ).text = f"{inst}  {a['night']}  {v - zero:+.2f} km/s"
        label(x0, 360, min(a["night"] for a in rec)[:7], 14)
        label(x0 + 275, 360, max(a["night"] for a in rec)[:7], 14, anchor="end")
    label(35, 401, "●  Observed, mean subtracted", 16, color, 700)
    label(
        337,
        401,
        "– –  Required −1.825 km/s/year, centered at each time midpoint",
        16,
        model,
        700,
    )
    label(
        35,
        430,
        "The three panels have different time spans. Only slopes are comparable. Two dates are shared between instruments.",
        14,
    )
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


if __name__ == "__main__":
    (ROOT / "velocity.svg").write_bytes(render(ROOT / "results"))
