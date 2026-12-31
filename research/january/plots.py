"""Offline quality-control plots for the two slots."""

import datetime as dt
import math


def panels(answer, results):
    if "series" not in answer:
        return "<h3>No two-night comparison available</h3><p>Check the frame flags below and the UTC metadata.</p>"
    out = [
        "<h3>Agreement across comparison stars</h3>",
        "<p>Each panel uses the January 2 median of that pair as zero. Points lower on the chart mean less light in the first aperture relative to the second. The error bars are formal per-frame errors. Only clean frames are shown. Each half spans 15:49 to 16:04 UTC.</p>",
        '<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,300px),1fr));gap:16px">',
    ]
    frames = [r for r, _, _ in results if not r["flags"]]
    keys = ["AC", "AD", "AE", "CD", "CE", "DE"]

    def offsets(k):
        zero = answer["series"][k]["first"]["median"]
        return [(r, r[k] - zero, r[k + "_err"]) for r in frames]

    for j, k in enumerate(keys):
        group = keys[:3] if j < 3 else keys[3:]
        values = [abs(delta) + err for key in group for r, delta, err in offsets(key)]
        lim = max(0.05, math.ceil(max(values) * 20) / 20)
        delta = answer["series"][k]["delta_mag"]
        label = k[0] + " minus " + k[1] + f" · {delta:+.3f} mag"
        items = [
            f'<div><b>{label}</b><svg viewBox="0 0 320 196" role="img" aria-label="{label}"><g font-size="11" fill="#e8f1ff">',
            '<path d="M45 99H312M179 24V174" stroke="#8e9cae" stroke-dasharray="3 3"/>',
            '<text x="79" y="15">January 2</text><text x="222" y="15">January 3</text>',
            f'<text y="29">−{lim:.2f}</text><text y="102">0</text><text y="177">+{lim:.2f}</text>',
        ]
        for r, v, err in offsets(k):
            t = dt.datetime.fromisoformat(r["mid_utc"])
            offset = (
                t - t.replace(hour=15, minute=49, second=0, microsecond=0)
            ).total_seconds()
            x = 48 + 136 * (t.day - 2) + 125 * offset / 900
            y = 99 + v * 75 / lim
            dy = err * 75 / lim
            color = "#8feede" if t.day == 2 else "#ffd289"
            items.append(
                f'<g fill="{color}" stroke="{color}"><title>Frame {r["frame"]} · {v:+.4f} ± {err:.4f} mag</title><path d="M{x} {y - dy}V{y + dy}"/><circle cx="{x}" cy="{y}" r="2.7"/></g>'
            )
        items.append("</g></svg></div>")
        out.append("".join(items))
    out.append("</div><h3>Individual images</h3>")
    return "".join(out)
