"""Generate an accessible SVG chart using only the derived phase series."""

import csv
import html
from pathlib import Path

here = Path(__file__).resolve().parent
source = here / "results/phase-series.csv"
if not source.exists():
    source = here.parent / "public/results/phase-series.csv"
with source.open() as f:
    rows = [a for a in csv.DictReader(f) if a["usable"] == "True"]
svg = [
    """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1152 644" width="1152" height="644" role="img" aria-labelledby="title desc">
<title id="title">The same two nights in two filters</title>
<desc id="desc">Clean measurements in the SkyMapper i and z bands. In both filters the November 25, 2017 deep window contains the second-faintest reading and the January 22, 2018 shallow window contains the faintest reading. Relative magnitudes use a separate baseline in each band. These are two nights, not four events.</desc>
<rect width="1152" height="644" rx="24" fill="#101820"/>
<g font-family="-apple-system,BlinkMacSystemFont,Arial,sans-serif">"""
]
pale = "#eff5fa"
muted = "#acbdd0"
deeper = "#ffbe75"
shallower = "#73decc"


def text(x, y, msg, size=20, color=muted, w=400, anchor="start", spacing=0):
    svg.append(
        f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{w}" text-anchor="{anchor}" letter-spacing="{spacing}">{html.escape(msg)}</text>'
    )


def dot(x, y, color, r=8, label=""):
    svg.append(
        f'<circle cx="{x:.2f}" cy="{y:.2f}" fill="{color}" r="{r}"><title>{html.escape(label)}</title></circle>'
    )


def line(x1, y1, x2, y2, color, width=1):
    svg.append(
        f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"/>'
    )


text(48, 49, "SKYMAPPER DR4    /    TIC 232274475", 16, shallower, 600, spacing=2.1)
text(48, 109, "The same two nights in two filters", 44, pale, 650)
text(
    48,
    147,
    "Each dot is one clean reading. Farther right means fainter than the usual brightness.",
    22,
)
for x, c, msg in [
    (56, "#71859b", "Other visits"),
    (262, deeper, "25 Nov 2017 · deep window"),
    (676, shallower, "22 Jan 2018 · shallow window"),
]:
    dot(x, 196, c, 8)
    text(x + 21, 203, msg, 20, pale, 500)
base = 412


def coord(v):
    return base + v * 5000


for t in [-0.04, 0, 0.04, 0.08, 0.12]:
    x = coord(t)
    line(x, 235, x, 478, "#405364" if t == 0 else "#283748", 1.8 if t == 0 else 1)
    text(x, 510, f"{t:+.2f}".replace("-", "−") if t else "0", 19, muted, 450, "middle")
for band, y in [("i", 300), ("z", 431)]:
    seq = sorted([a for a in rows if a["band"] == band], key=lambda a: float(a["drop"]))
    assert [r["event"] for r in seq[-2:]] == ["deep", "shallow"]
    text(48, y - 3, band + " band", 24, pale, 650)
    text(48, y + 24, str(len(seq)) + " visits", 18)
    used = []
    for a in seq:
        x = coord(float(a["drop"]))
        event = a["event"]
        off = 0
        for dx in [0, 1, -1, 2, -2, 3, -3, 4, -4]:
            if all((x - x0) ** 2 + (dx * 15.0 - y0) ** 2 > 14.5**2 for x0, y0 in used):
                off = dx * 15.0
                break
        used.append((x, off))
        color = {"": "#8599ae", "deep": deeper, "shallow": shallower}[event]
        dot(
            x,
            y + off,
            color,
            10 if event else 6.5,
            f"{a['utc'][:10]} UTC · {a['band']} · {float(a['drop']):+.4f} mag",
        )
        if event:
            text(x, y - 22, f"{float(a['drop']):+.3f}", 19, color, 650, "middle")
line(44, 550, 1108, 550, "#35485a")
text(
    48,
    584,
    "Magnitude difference from the out-of-window median in each band",
    19,
    pale,
    500,
)
text(
    48,
    615,
    "Four highlighted exposures span two nights. February’s flagged pair is excluded.",
    17,
)
text(1104, 615, "Zeel Patel  ·  Unreviewed", 17, muted, 450, "end")
svg.append("</g></svg>")
(here / "two-nights.svg").write_text("\n".join(svg))
