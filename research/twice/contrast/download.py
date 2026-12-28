"""Verify or download the 16 public FITS science cutouts and their masks."""

import hashlib
import time
import urllib.request
from pathlib import Path

from select_images import rows


def main():
    images = {r["expid"]: r for r in rows("../localize/sources.csv")}
    records = rows("masked.csv")
    assert len(images) == len(records) == 16
    for row in records:
        k = row["expid"]
        assert k.isdigit()
        url = images[k]["url"]
        assert url.startswith(
            "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/"
        )
        for folder, address, checksum in [
            ("cutouts", url, row["sha256"]),
            ("masks", url.replace("_sciimg.", "_mskimg."), row["mask_sha256"]),
        ]:
            p = Path(folder) / (k + ".fits")
            p.parent.mkdir(exist_ok=True)
            if p.is_file():
                data = p.read_bytes()
            else:
                print("Reading", address, flush=True)
                with urllib.request.urlopen(address, timeout=120) as response:
                    data = response.read()
                time.sleep(1)
            if hashlib.sha256(data).hexdigest() != checksum:
                raise ValueError(
                    f"Archive bytes differ for {p}. Compare the headers and pixels before continuing."
                )
            if not p.exists():
                p.write_bytes(data)
    print("All 32 archive downloads match.")


if __name__ == "__main__":
    main()
