"""Build the offline interactive from the measured time series and timing fits."""

import base64
import csv
import json
import os
import subprocess
from pathlib import Path
from statistics import mean

os.chdir(Path(__file__).resolve().parent)
data = Path("../../research/half")
deps = Path("../node_modules").resolve()
tools = deps / ".bin"


def read(name):
    with (data / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def panel(r):
    samples = read("robust-" + r["event"])

    def stream(k):
        out = []
        for n in range(-16, 16):
            block = [float(t[k]) for t in samples if n <= float(t["hour"]) * 2 < n + 1]
            out.append(round(mean(block), 3) if block else None)
        assert all(-35 <= v <= 76 for v in out if v is not None)
        return {"bins": out, "loss": round(float(r[k]), 3)}

    return {k: stream(k) for k in ["width", "box"]}


def curve(name):
    t = read(name)
    assert [float(r["delta_s"]) for r in t] == [j / 4 for j in range(-100, 101)]
    return [round(float(r["allowance_min"]), 5) for r in t]


results = read("robust")
assert [r["event"] for r in results] == ["half", "shallow", "deep"]
numbers = {
    "events": [panel(r) for r in results],
    "full": curve("profile"),
    "omitted": curve("omitted"),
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
    input='@import "tailwindcss" source(none); @source "./page.html"; @source "./story.ts";',
    text=True,
)
for family, folder, file, weight in [
    ("DM", "@fontsource-variable/dm-sans", "dm-sans-latin-wght-normal", "100 900"),
    ("IS", "@fontsource/instrument-serif", "instrument-serif-latin-400-normal", "400"),
]:
    font = base64.b64encode(
        (deps / folder / "files" / (file + ".woff2")).read_bytes()
    ).decode()
    css += f'@font-face{{font-family:{family};font-weight:{weight};font-display:swap;src:url(data:font/woff2;base64,{font}) format("woff2")}}'
    css += "/*" + (deps / folder / "LICENSE").read_text() + "*/"
repo = "https://github.com/Kapersky1337/which-star-blinked/tree/"
content = (
    Path("page.html")
    .read_text()
    .replace("__STYLE__", css)
    .replace("__SCRIPT__", script)
    .replace("__DATA__", json.dumps(numbers, separators=(",", ":")))
    .replace("__REPO__", repo + "main")
    .replace(
        "__FIXED__", repo + "4b21e0e9ce3b615a4d102bfc8b0789ff5ebf345b/research/january"
    )
)
assert chr(8212) not in content
Path("../../half.html").write_text(content)
