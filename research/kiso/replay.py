"""Run the photometry, matched-night check and comparison switches."""

import subprocess
import sys
from pathlib import Path

for step in (
    "fetch",
    "phot",
    "wider",
    "change",
    "graph",
    "switches",
    "radii",
    "matched_night",
):
    outputs = {"radii": "radii.csv", "matched_night": "matched_night.csv"}
    if step in outputs:
        data = subprocess.check_output([sys.executable, step + ".py"])
        Path(outputs[step]).write_bytes(data)
    else:
        subprocess.run([sys.executable, step + ".py"], check=True)
