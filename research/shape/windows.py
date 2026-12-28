"""Extract background-insensitive diagnostics from Gaia DR4 one-dimensional windows."""

from pathlib import Path
import csv, hashlib
import numpy as np

# Known shallow visits removed from morphology measurements.
TEST = {"37602977353233257", "91104105295790861", "91108197548619110"}


def rows(f):
    with Path(f).open() as stream:
        return list(csv.DictReader(stream))


def save(f, records):
    with Path(f).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def arr(text):
    return np.array([float(v.strip() or "nan") for v in text.strip("()").split(",")])


def parse(k, strict=False):
    raw = rows("inputs/" + k + ".csv")
    output = []
    for line in raw:
        tid = int(line["transit_id"])
        time = ((tid >> 17) & 0x000003FFFFFFFFFF) * 0.0002048
        fov = 1 + ((tid >> 15) & 3)
        row = (tid >> 12) & 7
        assert row == int(line["ccd_row"]) and fov in [1, 2]
        if line["g_class"] != "2" or np.any(arr(line["shape_af"]) != 11):
            continue
        a = {
            s: arr(line[s])
            for s in [
                "af19_samples",
                "ccd_proc_flags",
                "n_samp_al",
                "n_samp_ac",
                "sample_size_al",
                "gates",
                "ccd_acq_flags",
                "scan_pos_angle",
                "background",
            ]
        }
        flux = a["af19_samples"]
        if len(flux) != 12 + 18 * (7 if row == 4 else 8):
            raise ValueError(tid)
        profile = {}
        for j, y in enumerate(flux[12:].reshape(-1, 18), start=2):
            if strict and (
                len(a["ccd_proc_flags"]) < 20 or a["ccd_proc_flags"][j + 10] != 0
            ):
                continue
            if (
                a["n_samp_al"][j] != 18
                or a["n_samp_ac"][j] != 1
                or a["gates"][j] != 0
                or a["ccd_acq_flags"][j] != 64
                or a["ccd_proc_flags"][j] != 0
            ):
                continue
            step = a["sample_size_al"][j]
            angle = a["scan_pos_angle"][j]
            if not (58 < step < 60 and np.isfinite(angle) and np.isfinite(y).all()):
                continue
            profile[j] = (y, step, angle, a["background"][j])
        if len(profile) >= 4:
            output.append(
                dict(
                    key=k,
                    tid=str(tid),
                    time=time,
                    row=row,
                    fov=fov,
                    ac=tid & 4095,
                    profile=profile,
                )
            )
    return output


def process(strict=False):
    if Path("sources.csv").exists():
        for s in rows("sources.csv"):
            assert (
                hashlib.sha256(
                    (Path("inputs") / (s["key"] + ".csv")).read_bytes()
                ).hexdigest()
                == s["sha256"]
            )
    return {
        s["key"]: parse(s["key"], strict)
        for s in rows("field.csv")
        if Path("inputs/" + s["key"] + ".csv").exists()
    }


def match(a, b):
    return (
        a["fov"] == b["fov"] and a["row"] == b["row"] and abs(a["time"] - b["time"]) < 3
    )


def shape(y):
    f = np.abs(np.fft.rfft(y))
    return np.log(f[1] / f[[3, 2, 4]])


def matched(data, k="A", refs="CDE", variant=None):
    out = []
    for a in data[k]:
        if k == "A" and a["tid"] in TEST:
            continue
        joined = [b for s in refs if s in data for b in data[s] if match(a, b)]
        if not joined:
            continue
        values = []
        companions = set()
        for j, (v, step, angle, bg) in a["profile"].items():
            matched_profiles = [b for b in joined if j in b["profile"]]
            if not matched_profiles:
                continue
            v = v.copy()
            if variant:
                v = variant(v, step, angle, bg)
            contrasts = np.array(
                [shape(v) - shape(b["profile"][j][0]) for b in matched_profiles]
            )
            companions.update(b["key"] for b in matched_profiles)
            values.append([*np.median(contrasts, axis=0), step, angle, j])
        if len(values) < 4:
            continue
        s3, s2, s4, step, angle, _ = np.median(values, axis=0)
        out.append(
            dict(
                tid=a["tid"],
                fov=a["fov"],
                row=a["row"],
                theta=angle,
                step_mas=step,
                n=len(values),
                refs="".join(sorted(companions)),
                log13=s3,
                log12=s2,
                log14=s4,
            )
        )
    return sorted(out, key=lambda r: int(r["tid"]))


def diagnostics(rows, channel="log13"):
    x = np.array([r[channel] for r in rows])
    az = np.deg2rad(np.array([r["theta"] for r in rows])) * 2
    m = np.column_stack([np.cos(az), np.sin(az), np.ones(len(rows))])
    a, b, c = np.linalg.lstsq(m, x, rcond=None)[0]
    return dict(
        visits=len(rows),
        windows=sum(r["n"] for r in rows),
        mean=np.mean(x),
        rms=np.std(x),
        max_abs=np.max(np.abs(x)),
        harmonic_amp=np.hypot(a, b),
        axis_deg=np.rad2deg(np.arctan2(b, a) / 2) % 180,
        condition=np.linalg.cond(m),
    )


if __name__ == "__main__":
    d = process()
    print("Visits", [(s, len(x)) for s, x in d.items()])
    comparisons = []
    for k, refs in [
        ("A", "CDE"),
        ("A", "CD"),
        ("A", "E"),
        ("A", "P"),
        ("A", "Q"),
        ("C", "E"),
        ("D", "E"),
        ("E", "CD"),
        ("P", "E"),
        ("Q", "E"),
    ]:
        result = matched(d, k, refs)
        if len(result) < 4:
            continue
        summary = diagnostics(result)
        if k + refs == "ACDE":
            save("visits.csv", result)
        comparisons.append(dict(star=k, refs=refs, **summary))
        print(k, refs, *(round(a, 4) for a in summary.values()))
    save("matched.csv", comparisons)
