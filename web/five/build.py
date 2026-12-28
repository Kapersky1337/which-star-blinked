import base64
import os
import subprocess
from pathlib import Path

from payload import export

tools = Path("../node_modules").resolve()
bin = tools / ".bin"
web = Path.cwd()
dest = Path("../..")


def render():
    chart = export()
    subprocess.run(
        [
            bin / "tsc",
            "--strict",
            "--noEmit",
            "--target",
            "es2022",
            "--module",
            "esnext",
            "--moduleResolution",
            "bundler",
            web / "page.ts",
        ],
        check=True,
    )
    ts = (web / "page.ts").read_text()
    src = (web / "page.html").read_text()
    script = subprocess.check_output(
        [bin / "esbuild", "--loader=ts", "--target=es2020", "--bundle", "--minify"],
        text=True,
        input=ts,
    )
    rel = os.path.relpath(web, tools.parent)
    style = subprocess.check_output(
        [bin / "tailwindcss", "-i", "-", "--minify"],
        input=f'@import "tailwindcss" source(none); @source "{rel}/page.html"; @source "{rel}/page.ts";',
        text=True,
        cwd=tools.parent,
    )
    licenses = []
    for family, name, file, weight, face in [
        (
            "DM",
            "@fontsource-variable/dm-sans",
            "dm-sans-latin-wght-normal",
            "100 1000",
            "normal",
        ),
        (
            "IS",
            "@fontsource/instrument-serif",
            "instrument-serif-latin-400-normal",
            "400",
            "normal",
        ),
        (
            "IS",
            "@fontsource/instrument-serif",
            "instrument-serif-latin-400-italic",
            "400",
            "italic",
        ),
    ]:
        folder = tools / name
        font = base64.b64encode(
            (folder / "files" / (file + ".woff2")).read_bytes()
        ).decode("ascii")
        style += f'@font-face{{font-family:{family};font-weight:{weight};font-style:{face};font-display:swap;src:url(data:font/woff2;base64,{font}) format("woff2")}}'
        lic = (folder / "LICENSE").read_text()
        if lic not in licenses:
            licenses.append(lic)
    content = (
        src.replace("__DATA__", chart)
        .replace("__STYLE__", style)
        .replace("__SCRIPT__", script)
        .replace(
            "</head>",
            '<script type="text/plain" id="font-licenses">'
            + "\n".join(licenses)
            + "</script></head>",
        )
    )
    assert "\u2014" not in content
    (dest / "five.html").write_text(content)


if __name__ == "__main__":
    render()
