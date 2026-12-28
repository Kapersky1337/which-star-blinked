"""Download public ESA files or check a previous download."""

from pathlib import Path
from hashlib import sha256
import csv
import subprocess

base = Path("inputs")
base.mkdir(exist_ok=True)
for item in csv.DictReader(Path("sources.csv").open()):
    path = base / item["file"]
    data = (
        path.read_bytes()
        if path.exists()
        else subprocess.check_output(
            ["curl", "-fLsS", "--max-time", "150", "--retry", "2", item["url"]]
        )
    )
    if sha256(data).hexdigest() != item["sha256"]:
        raise ValueError(
            f"Archive response changed for {path}. Check content and ordering before replay."
        )
    if not path.exists():
        path.write_bytes(data)
    print(path, "checked")
