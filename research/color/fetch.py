"""Re-download the 13 DR4 epoch series and one crowding table. Leave existing data in place."""

import csv
import hashlib
import json
import subprocess
from pathlib import Path

folder = Path("inputs")
folder.mkdir(exist_ok=True)
files = {
    s["id"] + ".csv": s
    for s in csv.DictReader(Path("sources.csv").read_text().splitlines())
}
files["crowding.csv"] = json.loads(Path("crowding.json").read_text())
for name, source in files.items():
    path = folder / name
    data = (
        path.read_bytes()
        if path.exists()
        else subprocess.check_output(
            ["curl", "-fsSL", "--max-time", "120", "--retry", "2", source["url"]]
        )
    )
    if hashlib.sha256(data).hexdigest() != source["sha256"]:
        raise ValueError(
            f"Unexpected bytes in {name}. Check the archive version, row order and contents before replay."
        )
    if not path.exists():
        path.write_bytes(data)
    print(name, "checked")
