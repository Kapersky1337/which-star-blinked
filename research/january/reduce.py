"""Read local, calibrated, unstacked FITS. Write private diagnostics into a new folder."""

import argparse
import csv
import datetime as dt
import html
import json
import math
import re
from pathlib import Path

import numpy as np
from astropy.io.fits.verify import VerifyError
from astropy.wcs import NoConvergence

from photometry import INTERVALS, LOG, mad, positive, reduce_frame
from plots import panels

CREDIT = "Zeel Patel, a researcher"
COLUMNS = ("ACD", "AC", "AD", "AE", "CD", "CE", "DE", "ACD_small", "ACD_large")
SOURCES = {
    "NO_READOUT": "No qualified comparison",
    "REVIEW": "Review the control failures before interpreting any change",
    "FAINTER": "The A aperture was fainter relative to all three comparisons in this sample",
    "BRIGHTER": "The A aperture was brighter relative to all three comparisons in this sample",
    "NO_CLEAR_CHANGE": "No clear change in the A aperture passed the screening criteria",
}


def time_of(iso):
    return dt.datetime.fromisoformat(iso)


def quality(frame, stars, expected):
    flags = frame["flags"]
    if frame["filter"].casefold() != expected.casefold():
        flags.append("wrong_filter")
    if abs(frame["exposure"] - 75) > 0.5:
        flags.append("wrong_duration")
    utc = time_of(frame["mid_utc"])
    day = utc.date().isoformat()
    if day not in INTERVALS:
        flags.append("wrong_date")
    off = (
        utc - utc.replace(hour=15, minute=49, second=0, microsecond=0)
    ).total_seconds()
    if not 0 <= off <= 900:
        flags.append("outside_slot")
    if "ACD" not in frame:
        flags.append("primary_unavailable")
    for who in "ACDE":
        if stars[who]["flags"]:
            flags.append("check_" + who)
    if not all(key in frame for key in COLUMNS):
        flags.append("missing_control")
    frame["night"] = day


def str_flags(row):
    return ", ".join(row["flags"]) or "ok"


def run(
    files, expected="rp", gain=None, linear_limit=None, date_is_mid=False, preview=False
):
    results = []
    for i, path in enumerate(files):
        try:
            frame, stars, thumbs = reduce_frame(
                path,
                gain=gain,
                linear_limit=linear_limit,
                date_is_mid=date_is_mid,
                preview=preview,
            )
            quality(frame, stars, expected)
        except (
            OSError,
            ValueError,
            TypeError,
            KeyError,
            IndexError,
            ArithmeticError,
            RuntimeError,
            NoConvergence,
            VerifyError,
        ) as ex:
            note = str(ex)
            flag = (
                note
                if re.fullmatch(r"[a-z_]{3,45}", note)
                else "invalid_fits_or_header_" + type(ex).__name__
            )
            frame = {"flags": [flag]}
            stars, thumbs = {}, {}
        frame["frame"] = f"{i + 1:02d}"
        results.append((frame, stars, thumbs))
    results.sort(key=lambda row: row[0].get("mid_utc", "Z"))
    accepted = []
    for frame, _, _ in results:
        if frame["flags"]:
            continue
        if any(frame["sha256"] == r["sha256"] for r in accepted):
            frame["flags"].append("duplicate")
        elif any(
            abs((time_of(frame["mid_utc"]) - time_of(r["mid_utc"])).total_seconds())
            < (frame["exposure"] + r["exposure"]) / 2 - 0.5
            for r in accepted
        ):
            frame["flags"].append("overlapping_exposure")
        else:
            accepted.append(frame)
    return results


def contrast(rows, k):
    v = np.array([r[k] for r in rows])
    floor = 0.010
    sig = math.sqrt(sum(r.get(k + "_err", 0) ** 2 for r in rows)) / len(rows)
    robust = mad(v)
    width = max(floor, 1.253 * sig, 1.253 * robust / math.sqrt(len(v)))
    return {
        "median": float(np.median(v)),
        "scatter": robust,
        "span": float(np.ptp(v)),
        "width": width,
    }


def assess(results):
    frames = [t[0] for t in results]
    dates = [
        [r for r in frames if not r["flags"] and r["night"] == day] for day in INTERVALS
    ]
    counts = list(map(len, dates))
    answer = {
        "credit": CREDIT,
        "screen": "NO_READOUT",
        "accepted": counts,
        "received": len(frames),
        "b_accepted": [sum("BCD" in r for r in series) for series in dates],
        "warnings": [],
    }
    warnings = answer["warnings"]
    if min(counts) < 4:
        warnings.append("fewer_than_four_clean_frames_on_a_night")
    if max(counts) > 6:
        warnings.append("more_than_six_frames_on_a_night")
    if min(counts) == 0:
        return answer
    keys = list(COLUMNS)
    if answer["b_accepted"] == counts:
        keys.append("BCD")
    table = {}
    for k in keys:
        a, b = [contrast(night, k) for night in dates]
        delta = b["median"] - a["median"]
        table[k] = {
            "first": a,
            "second": b,
            "delta_mag": delta,
            "heuristic_width": math.hypot(a["width"], b["width"]),
            "loss_percent": -100 * math.expm1(-delta / LOG),
        }
    answer["series"] = table
    primary = table["ACD"]
    diff = primary["delta_mag"]
    for key in ("CD", "CE", "DE"):
        row = table[key]
        if abs(row["delta_mag"]) > 0.05:
            warnings.append(key + "_night_shift")
        if (
            max(row[n]["scatter"] for n in ("first", "second")) > 0.055
            or max(row[n]["span"] for n in ("first", "second")) > 0.13
        ):
            warnings.append(key + "_unstable")
    if max(primary[n]["span"] for n in ("first", "second")) > 0.15:
        warnings.append("large_within_night_variation")
    if (
        max(abs(table[k]["delta_mag"] - diff) for k in ("ACD_small", "ACD_large"))
        > 0.04
    ):
        warnings.append("aperture_sensitive")
    if "BCD" in table and abs(table["BCD"]["delta_mag"]) > 0.06:
        warnings.append("B_changed")
    # A compromised image should never silently vanish from a two-night comparison.
    for frame, _, _ in results:
        if any("check_" + x in frame["flags"] for x in "ACDE"):
            warnings.append("flagged_star_in_input")
            break
    if any(r["flags"] for r in frames):
        warnings.append("excluded_input")
    if min(counts) < 4:
        return answer
    if warnings:
        answer["screen"] = "REVIEW"
        return answer
    if abs(diff) >= max(0.08, 3 * primary["heuristic_width"]) and all(
        math.copysign(1, diff) * table[k]["delta_mag"] > 0.05
        for k in ("AC", "AD", "AE")
    ):
        answer["screen"] = "FAINTER" if diff > 0 else "BRIGHTER"
    else:
        answer["screen"] = "NO_CLEAR_CHANGE"
    return answer


def save_table(path, rows, first):
    columns = first + sorted(set().union(*(r.keys() for r in rows)) - set(first))
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, columns)
        out.writeheader()
        for r in rows:
            values = {}
            for k, v in r.items():
                if k == "flags":
                    v = "|".join(v)
                if isinstance(v, str) and v.startswith(("=", "+", "-", "@")):
                    v = "'" + v
                if isinstance(v, float):
                    v = round(v, 8)
                values[k] = v
            out.writerow(values)


def fmt(value):
    return "n/a" if value is None else f"{value:.4f}"


def report(answer, results):
    lines = [
        "# January field check",
        "",
        CREDIT,
        "",
        "**" + SOURCES[answer["screen"]] + ".**",
        "",
        f"Usable frames on January 2 and 3 UTC, respectively, were {answer['accepted'][0]} and {answer['accepted'][1]} of {answer['received']} total inputs.",
        "",
        "A positive change means the first aperture in the pair was fainter on January 3. The statistic compares nightly medians. The width is a screening scale, with no confidence or detection probability attached.",
        "",
    ]
    if answer["warnings"]:
        lines.extend(["Hold for review. " + ", ".join(answer["warnings"]) + ".", ""])
    if "series" in answer:
        lines.extend(
            [
                "|Series|Jan 2 mag|Jan 3 mag|Change mag|Width mag|Relative loss %|",
                "|---|---:|---:|---:|---:|---:|",
            ]
        )
        for k, r in answer["series"].items():
            widths = (
                fmt(r["heuristic_width"])
                if k not in ("ACD_small", "ACD_large")
                else "sensitivity only"
            )
            lines.append(
                f"|{k}|{fmt(r['first']['median'])}|{fmt(r['second']['median'])}|{r['delta_mag']:+.4f}|{widths}|{r['loss_percent']:+.2f}|"
            )
    lines.extend(
        [
            "",
            "ACD compares A with the geometric mean flux of C and D. The 3 and 5 arcsecond apertures test sensitivity to the primary seeing-scaled radius. AC, AD and AE are separate reference checks. CD, CE and DE compare the controls to one another.",
            "",
        ]
    )
    if "BCD" not in answer.get("series", {}):
        lines.extend(
            [
                "B is unavailable for a complete control comparison. No inference about B is possible. See the individual flags, especially saturation.",
                "",
            ]
        )
    lines.extend(
        [
            "These short visits cannot establish an eclipse, which unresolved source varied, orbital period, or timing. Changes in seeing, calibration or extinction can mimic differences. A flat result cannot exclude a missed event. Confirm the clock, detector linearity, stellar centering and comparison stability before interpreting.",
            "",
            "|Frame|Midpoint UTC|ACD mag|Error mag|FWHM arcsec|Screen|B flags|",
            "|---|---|---:|---:|---:|---|---|",
        ]
    )
    for r, stars, _ in results:
        flags = str_flags(stars["B"]) if "B" in stars else "n/a"
        lines.append(
            f"|{r['frame']}|{r.get('mid_utc', 'n/a')}|{fmt(r.get('ACD'))}|{fmt(r.get('ACD_err'))}|{fmt(r.get('fwhm_arcsec'))}|{str_flags(r)}|{flags}|"
        )
    return "\n".join(lines) + "\n"


def review(answer, results):
    out = [
        """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>January field review</title>
<style>body{max-width:1080px;margin:32px auto;padding:0 16px;color:#e8f1ff;background:#0e1828;font:16px/1.45 system-ui}h1{letter-spacing:-.04em}svg{width:100%;display:block}a{color:#8feede}.frames{display:grid;grid-template-columns:repeat(auto-fit,minmax(142px,1fr));gap:12px}section{border-top:1px solid #587086;margin-top:32px}small{overflow-wrap:anywhere}b{color:#92e6dd}.warn{color:#ffd289}img{image-rendering:pixelated}</style><main><h1>January field review</h1>""",
        "<p>"
        + CREDIT
        + "</p><h2>"
        + SOURCES[answer["screen"]]
        + '.</h2><p>Review the <a href="report.md">report</a>, <a href="frames.csv">frame measurements</a> and <a href="stars.csv">individual flags</a> before interpreting. These visits cannot establish an eclipse or identify an unresolved source.</p>',
        panels(answer, results),
        "<p>Panel intensity is scaled separately for each star. The ring is the primary aperture. Red pixels are flagged. Use the measurements for brightness comparisons. Detector axes point right and up.</p>",
    ]
    for r, stars, thumbs in results:
        out.append(
            f"<section><h2>Frame {r['frame']} · {r.get('mid_utc', 'unknown UTC')}</h2><p>{str_flags(r)} · ACD {fmt(r.get('ACD'))} mag · error {fmt(r.get('ACD_err'))}</p><div class='frames'>"
        )
        for k, s in stars.items():
            cls = "warn" if s["flags"] else ""
            out.append(f"<div><b class='{cls}'>{k} · {fmt(s.get('snr'))} S/N</b>")
            if k in thumbs:
                a = thumbs[k]
                out.append(
                    f'''<svg viewBox="0 0 {a["n"]} {a["n"]}" role="img" aria-label="Aperture on star {k}"><image width="{a["n"]}" height="{a["n"]}" href="data:image/png;base64,{a["image"]}"/><circle cx="{a["cx"]}" cy="{a["cy"]}" r="{a["r"]}" fill="none" stroke="#74e7dd" stroke-width=".24"/></svg>'''
                )
            out.append(
                f"<small class='{cls}'>{html.escape(str_flags(s))}</small></div>"
            )
        out.append("</div></section>")
    out.append("</main></html>")
    return "".join(out)


def write_results(folder, results):
    answer = assess(results)
    folder.mkdir(parents=True, exist_ok=False)
    save_table(
        folder / "frames.csv",
        [r for r, _, _ in results],
        ["frame", "mid_utc", "flags", "ACD", "ACD_err"],
    )
    save_table(
        folder / "stars.csv",
        [
            dict(frame=r["frame"], star=k, **s)
            for r, stars, _ in results
            for k, s in stars.items()
        ],
        ["frame", "star", "flags", "flux", "flux_err"],
    )
    (folder / "summary.json").write_text(
        json.dumps(answer, indent=2, allow_nan=False) + "\n"
    )
    (folder / "report.md").write_text(report(answer, results))
    (folder / "review.html").write_text(review(answer, results))
    return answer


def main():
    parser = argparse.ArgumentParser(
        description="January 2027 differential photometry. Local calibrated FITS only."
    )
    parser.add_argument(
        "inputs", nargs="+", type=Path, help="FITS files or flat directories"
    )
    parser.add_argument("--out", type=Path, required=True, help="New result directory")
    parser.add_argument(
        "--filter",
        default="rp",
        help="Exact common red filter label in the FITS headers",
    )
    parser.add_argument(
        "--date-is-mid",
        action="store_true",
        help="DATE-OBS and equivalent fields give mid-exposure times",
    )
    parser.add_argument("--gain", type=float, help="Verified electrons per image count")
    parser.add_argument(
        "--linear-limit",
        type=float,
        help="Verified upper linear pixel value in these image units",
    )
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Output directory already exists")
    if any(v is not None and not positive(v) for v in [args.gain, args.linear_limit]):
        parser.error("Detector parameters must be positive")
    paths = []
    for item in args.inputs:
        if item.is_dir():
            paths.extend(
                sorted(
                    x
                    for x in item.iterdir()
                    if x.is_file()
                    and re.search(r"\.(fits?|fts)(\.gz|\.fz)?$", x.name, re.IGNORECASE)
                )
            )
        elif item.is_file():
            paths.append(item)
        else:
            parser.error("Input not found")
    if not paths:
        parser.error("No FITS images found")
    results = run(
        paths,
        expected=args.filter,
        gain=args.gain,
        linear_limit=args.linear_limit,
        date_is_mid=args.date_is_mid,
        preview=True,
    )
    answer = write_results(args.out, results)
    print(SOURCES[answer["screen"]] + ".")
    print("Clean frames", *answer["accepted"])
    return 2 if answer["screen"] in ("NO_READOUT", "REVIEW") else 0


if __name__ == "__main__":
    raise SystemExit(main())
