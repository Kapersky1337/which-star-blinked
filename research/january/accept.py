"""Exercise offline reduction on simulated FITS. Each fixture is cleaned on exit."""

import csv
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from astropy.io import fits

from photometry import HERE
from reduce import assess, run
from synthetic import pair

# Model choices were made on seed 100. Trials below use separate seeds and PSF/pointing changes.
TRIALS = [
    ("null", 909390, "NO_CLEAR_CHANGE", {}),
    (
        "null_seeing_shift",
        224401,
        "NO_CLEAR_CHANGE",
        {"fwhm": (2.2, 3.95), "scale": 0.81, "transparency": (0.8, 1.2)},
    ),
    (
        "shallow_positive",
        203149,
        "FAINTER",
        {"depth": 0.12, "scale": 0.76, "write_error": True},
    ),
    (
        "deep_positive",
        77135,
        "FAINTER",
        {"depth": 0.322, "fwhm": (3.7, 2.3), "scale": 0.85},
    ),
    (
        "deep_low_throughput",
        60187,
        "FAINTER",
        {"depth": 0.237, "fwhm": (3.2, 3.0), "scale": 1.1, "transparency": (1, 0.57)},
    ),
    ("brighter", 60123, "BRIGHTER", {"depth": -0.22}),
    ("comparison_C", 90197, "REVIEW", {"error_target": "C"}),
    ("comparison_D", 837885, "REVIEW", {"error_target": "D", "depth": 0.29}),
    ("comparison_E", 765455, "REVIEW", {"error_target": "E"}),
    ("B_only", 89229, "REVIEW", {"error_target": "B", "b_ratio": 1.6}),
    ("centroid", 772217, "NO_READOUT", {"depth": 0.32, "error_target": "centroid"}),
    ("bad_pixels", 110132, "NO_READOUT", {"depth": 0.31, "error_target": "dq"}),
    ("broad_A", 194129, "NO_READOUT", {"depth": 0.30, "error_target": "tracking"}),
]


def exercise():
    output = {}
    for name, seed, expected, args in TRIALS:
        with tempfile.TemporaryDirectory(dir=HERE) as folder:
            files = pair(Path(folder), seed, **args)
            rows = run(files)
            result = assess(rows)
            assert result["screen"] == expected, (
                name,
                result["screen"],
                result["warnings"],
                result["accepted"],
            )
            loss = result.get("series", {}).get("ACD", {}).get("loss_percent")
            if expected in ("NO_CLEAR_CHANGE", "FAINTER", "BRIGHTER"):
                assert result["accepted"] == [6, 6]
                assert abs(loss - 100 * args.get("depth", 0)) < 3, (name, loss)
                assert result["b_accepted"] == [0, 0]
                assert all(
                    "saturated_or_nonlinear" in s["B"]["flags"] for _, s, _ in rows
                )
            if name == "B_only":
                assert "B_changed" in result["warnings"]
            if name == "centroid":
                assert all(
                    "centroid_mismatch" in s["A"]["flags"] for _, s, _ in rows[6:]
                )
            if name == "bad_pixels":
                assert all("bad_core" in s["A"]["flags"] for _, s, _ in rows[6:])
            output[name] = {
                "seed": seed,
                "injected_A_loss_pct": 100 * args.get("depth", 0),
                "screen": result["screen"],
                "accepted": result["accepted"],
                "rebuilt_A_loss_pct": round(loss, 3) if loss is not None else None,
                "warnings": result["warnings"],
            }
    return output


def edge_cases():
    with tempfile.TemporaryDirectory(dir=HERE) as folder:
        top = Path(folder)
        raw = top / "raw"
        raw.mkdir()
        paths = pair(raw, 572818, depth=0.306)
        before = [hashlib.sha256(f.read_bytes()).hexdigest() for f in paths]
        out = top / "sample"
        cmd = [sys.executable, str(HERE / "reduce.py"), str(raw), "--out", str(out)]
        process = subprocess.run(cmd, check=True, capture_output=True)
        assert b"fainter" in process.stdout
        assert subprocess.run(cmd, check=False, capture_output=True).returncode != 0
        after = [hashlib.sha256(f.read_bytes()).hexdigest() for f in paths]
        assert after == before
        summary = json.loads((out / "summary.json").read_text())
        assert summary["accepted"] == [6, 6]
        rows = list(csv.DictReader((out / "frames.csv").read_text().splitlines()))
        assert len(rows) == 12 and rows[0]["mid_utc"] == "2027-01-02T15:49:42.500Z"
        assert [r["sha256"] for r in rows] == before
        assert len((out / "stars.csv").read_text().splitlines()) == 61
        assert (out / "review.html").read_text().count("data:image/png;base64,") == 60
        for f in out.iterdir():
            assert str(top) not in f.read_text() and "00.fits" not in f.read_text()
        assert assess(run(paths[:6]))["screen"] == "NO_READOUT"
        assert assess(run(paths[:9]))["screen"] == "NO_READOUT"
        assert run([paths[0], paths[0]])[1][0]["flags"] == ["duplicate"]

        def alter(tag, change):
            dest = top / (tag + ".fits")
            with fits.open(paths[0]) as hdus:
                change(hdus[0].header)
                hdus.writeto(dest)
            return dest

        for key, value, flag in [
            ("FILTER", "g", "wrong_filter"),
            ("EXPTIME", 30, "wrong_duration"),
            ("TIMESYS", "TT", "non_utc"),
            ("DATE-OBS", "2027-01-02T19:49:00", "outside_slot"),
            ("DATE-OBS", "2025-01-02T15:49:00", "wrong_date"),
        ]:
            p = alter(flag, lambda h, k=key, v=value: h.__setitem__(k, v))
            assert flag in run([p])[0][0]["flags"], flag
        missing = alter("no_limit", lambda h: h.remove("SATURATE"))
        assert "unknown_linearity" in run([missing])[0][1]["A"]["flags"]
        assert run([missing], linear_limit=16000)[0][0]["flags"] == []
        no_gain = alter(
            "ambiguous_gain", lambda h: h.__setitem__("GAIN", (335, "driver setting"))
        )
        assert "unknown_noise" in run([no_gain])[0][1]["A"]["flags"]
        assert not run([no_gain], gain=1.4)[0][0]["flags"]
        overlap = alter(
            "time_overlap", lambda h: h.__setitem__("DATE-OBS", "2027-01-02T15:49:40")
        )
        assert "overlapping_exposure" in run([paths[0], overlap])[1][0]["flags"]
        no_wcs = alter("wcs", lambda h: h.remove("CTYPE1"))
        assert run([no_wcs])[0][0]["flags"]
        assert (
            "saturated_or_nonlinear"
            in run([paths[0]], linear_limit=1500)[0][1]["A"]["flags"]
        )
        broken = top / "corrupt.fits"
        broken.write_bytes(b"invalid")
        assert run([broken])[0][0]["flags"]
        with fits.open(paths[0]) as hdus:
            fz = top / "compressed.fits.fz"
            fits.HDUList(
                [
                    fits.PrimaryHDU(),
                    fits.CompImageHDU(hdus[0].data, hdus[0].header, name="SCI"),
                ]
            ).writeto(fz)
        assert abs(run([fz])[0][0]["ACD"] - float(rows[0]["ACD"])) < 0.003
        assert run([paths[0]], date_is_mid=True)[0][0]["mid_utc"].endswith(
            "15:49:05.000Z"
        )
    return "passed"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    tests = exercise()
    tests["FITS_and_cli"] = edge_cases()
    print(json.dumps(tests, indent=2))
