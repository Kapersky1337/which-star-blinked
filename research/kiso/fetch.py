"""Check the 26 original Kiso stacks and obtain missing public files."""

import csv
import hashlib
import subprocess
import time
from pathlib import Path

manifest = list(csv.DictReader(Path("sources.csv").read_text().splitlines()))
assert len(manifest) == 26
folder = Path("raw")
folder.mkdir(exist_ok=True)
for r in manifest:
    path = folder / r["filename"]
    assert path.parent == folder and path.suffix == ".fits"
    assert r["url"].startswith("https://tomoe.mtk.ioa.s.u-tokyo.ac.jp/data/archive/")
    data = (
        path.read_bytes()
        if path.exists()
        else subprocess.check_output(
            ["curl", "-fsSL", "--max-time", "120", "--retry", "2", r["url"]]
        )
    )
    if hashlib.sha256(data).hexdigest() != r["sha256"]:
        raise ValueError(
            "Unexpected archive content for "
            + path.name
            + ". Check the observation and current version before continuing."
        )
    if not path.exists():
        path.write_bytes(data)
        time.sleep(1)
    print(r["exp"], "checked")
assert sorted(p.name for p in folder.glob("*.fits")) == sorted(
    r["filename"] for r in manifest
)
