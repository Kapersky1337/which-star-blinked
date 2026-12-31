"""Embed the measured light losses, geometry assignments and velocity checks in bright.html."""

import argparse
import base64
import csv
import json
import os
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--repo", type=Path, default=HERE.parents[1])
parser.add_argument("--output", type=Path, default=HERE.parents[1] / "bright.html")
args = parser.parse_args()
root = args.repo.resolve()
output = args.output.resolve()
data = root / "research" / "bright"
deps = (root / "web" / "node_modules").resolve()
tools = deps / ".bin"
os.chdir(HERE)


def read(filename):
    with (data / filename).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def by(rows, sector, minutes=None):
    return [
        r
        for r in rows
        if int(r["sector"]) == sector
        and (minutes is None or int(r["extra_min"]) == minutes)
    ]


limits = read("light/limits.csv")
cases = read("light/summary.csv")
observed = read("light/observations.csv")
assert len(limits) == 240 and len(cases) == 6 and len(observed) == 4
sectors = {}
for sector in (6, 33):
    events = {e["event"]: e for e in by(observed, sector)}
    assert len(events) == 2
    sample = events["shallow"]
    assert sample["crowdsap"] == events["deep"]["crowdsap"]
    losses = [float(events[e]["loss"]) for e in ("shallow", "deep")]
    assert 0 < losses[0] < losses[1] < 0.0055
    groups = {}
    for minutes in (0, 10, 30):
        rows = by(limits, sector, minutes)
        (case,) = by(cases, sector, minutes)
        assert len(rows) == int(case["assignments"]) == 40
        assert {int(r["row"]) for r in rows} == set(range(24))
        choices = []
        for row in rows:
            shape = [
                float(row[k])
                for k in (
                    "blocked_min_s",
                    "blocked_min_d",
                    "d_max_s",
                    "d_max_d",
                    "occultor_s",
                    "occultor_d",
                )
            ]
            a, b = shape[:2]
            assert 0 < a <= 1 and 0 < b <= 1
            assert abs(shape[4] * shape[5] - 1) < 1e-10
            assert (
                abs(0.01 * (1 / a + 1 / b) - float(row["pair_max_at_one_pct"])) < 1e-12
            )
            assert (
                abs(losses[0] / a + losses[1] / b - float(row["pair_max_if_exact"]))
                < 1e-12
            )
            choices.append(shape)
        maximum = max(1 / r[0] + 1 / r[1] for r in choices)
        assert abs(maximum * 0.01 - float(case["pair_max_at_one_pct"])) < 1e-12
        assert abs(0.9 / maximum - float(case["min_one_drop_if_pair_90pct"])) < 1e-12
        groups[minutes] = choices
    sectors[sector] = {
        "cadence": int(float(sample["cadence_min"])),
        "position": float(sample["crowdsap"]),
        "loss": losses,
        "groups": groups,
    }

rv = sorted(read("visits/visits.csv"), key=lambda r: r["visit_utc_mid"])
gaia = read("motion-samples.csv")
v = [float(r["observed_minus_median_kms"]) for r in gaia]
assert len(v) == 28 and len({r["day_tdb"] for r in gaia}) == 21
assert round(max(v) - min(v), 2) == 4.11
assert len(rv) == 2 and [r["visit_utc_mid"][:4] for r in rv] == ["2021", "2023"]
assert all(float(r["distance_B_arcsec"]) < 0.1 for r in rv)
numbers = {
    "sectors": sectors,
    "apogee": [float(r["vrad_kms"]) for r in rv],
    "span": max(v) - min(v),
    "visits": len(v),
}

subprocess.run(
    [
        tools / "tsc",
        "--strict",
        "--noEmit",
        "--target",
        "ES2022",
        "--module",
        "ESNext",
        "--moduleResolution",
        "bundler",
        "story.ts",
    ],
    check=True,
)
script = subprocess.check_output(
    [tools / "esbuild", "story.ts", "--bundle", "--target=es2022", "--minify"],
    text=True,
)
css = subprocess.check_output(
    [tools / "tailwindcss", "-i", "-", "--minify"],
    input=f'@import "{deps}/tailwindcss/index.css" source(none); @source "./page.html"; @source "./story.ts";',
    text=True,
)
for family, folder, name, weight in [
    ("DM", "@fontsource-variable/dm-sans", "dm-sans-latin-wght-normal", "100 900"),
    ("IS", "@fontsource/instrument-serif", "instrument-serif-latin-400-normal", "400"),
]:
    font = base64.b64encode(
        (deps / folder / "files" / (name + ".woff2")).read_bytes()
    ).decode()
    css += f'@font-face{{font-family:{family};font-weight:{weight};font-display:swap;src:url(data:font/woff2;base64,{font}) format("woff2")}}'
    css += "/*" + (deps / folder / "LICENSE").read_text() + "*/"
page = (
    (HERE / "page.html")
    .read_text()
    .replace("__STYLE__", css)
    .replace("__SCRIPT__", script)
    .replace("__DATA__", json.dumps(numbers, separators=(",", ":"), allow_nan=False))
    .replace(
        "__REPO__",
        "https://github.com/Kapersky1337/which-star-blinked/tree/main/research",
    )
)
assert chr(8212) not in page and "__REPO__" not in page
output.write_text(page)
print(
    "Built bright.html from 240 assignments, four TESS samples and 30 spectroscopic visits."
)
