"""Paired blue and red photometry of TIC 232274475 from Gaia DR4."""

import csv
import json
from hashlib import sha256
from math import hypot, isfinite, log
from pathlib import Path
from statistics import median

A = "3122969475108587520"
CENTERS = (1483.80941343, 1486.45488281)
P = 20.15665269
BANDS = ["bp", "rp"]
STRICT = 65535 ^ (3584 + 128)
B = "3122969475108584320"


def btjd(x):
    t = float(x)
    return (
        (t - 1802.5)
        - 1.550519768e-8 * (t + 2455197.5 - 2443144.5003725)
        - 0.0000655 / 86400
    )


def offset(t, c):
    n = round((t - c) / P)
    return (t - c) - n * P


def emit(name, rows):
    with open(name, "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def mad(values):
    center = median(values)
    return 1.4826 * median(abs(x - center) for x in values)


def load(path):
    records = []
    for row in csv.DictReader(path.read_text().splitlines()):
        if not all(
            row.get(k) and isfinite(float(row[k]))
            for k in ["g_obs_time"]
            + [
                b + "_" + s
                for b in BANDS
                for s in ("mag", "obs_time", "flux_over_error")
            ]
        ):
            continue
        delta = [offset(btjd(row[b + "_obs_time"]), c) for b in BANDS for c in CENTERS]
        f = tuple(int(v) for v in row["phot_ccd_proc_flags"].strip("()").split(","))
        assert len(f) == 12 and path.stem == row["source_id"]
        d = {
            "sid": row["source_id"],
            "key": row["transit_id"],
            "t": btjd(row["g_obs_time"]),
            "test": max(abs(delta[i]) for i in (0, 2)) <= 0.08470,
            "other": min(map(abs, delta)) > 0.20,
            "dt": 86400 * (float(row["rp_obs_time"]) - float(row["bp_obs_time"])),
        }
        d["xp"] = any(int(v) for v in row["xp_ccd_info_flags"].strip("()").split(","))
        for i, b in enumerate(BANDS):
            d[b] = float(row[b + "_mag"])
            d[b + "_sigma"] = 2.5 / log(10) / float(row[b + "_flux_over_error"])
            d[b + "_flag"] = f[10 + i]
        records.append(d)
    return records


def scaled(records, mask, events):
    records = [
        {
            **d,
            "other": d["other"]
            and (mask < STRICT or min(abs(d["t"] - t) for t in events) > 0.5),
        }
        for d in records
    ]
    keeps = [
        d
        for d in records
        if (d["bp_flag"] | d["rp_flag"]) & mask == 0
        and not (mask >= STRICT and d["xp"])
    ]
    out = [d for d in keeps if d["other"]]
    if len(out) < 5:
        return []
    m = {b: median(r[b] for r in out) for b in BANDS}
    return [{**r, **{b: r[b] - m[b] for b in BANDS}} for r in keeps]


def attenuation(dm):
    return 1.0 - 10.0 ** (-0.4 * dm)


def measure(samples):
    rows = []
    for a in samples[A]:
        same = []
        for sid, records in samples.items():
            if sid == A:
                continue
            others = [r for r in records if abs(a["t"] - r["t"]) * 86400 <= 10.0]
            assert len(others) <= 1
            same += others
        x = {
            "transit": a["key"],
            "btjd": a["t"],
            "cycle": round((a["t"] - CENTERS[0]) / P),
            "hours": offset(a["t"], CENTERS[0]) * 24,
            "br_gap_seconds": a["dt"],
            "test": int(a["test"]),
            "baseline": int(a["other"]),
            "controls": len(same),
            "bp_flag": a["bp_flag"],
            "rp_flag": a["rp_flag"],
            "bp_mag": a["bp"],
            "rp_mag": a["rp"],
            "raw_color": a["bp"] - a["rp"],
            "formal_color_error": hypot(a["bp_sigma"], a["rp_sigma"]),
        }
        if len(same) >= 5:

            def difference(b, field, target=a):
                return target[b] - median(row[b] for row in field)

            b, r = [difference(i, same) for i in BANDS]
            fb, fr = map(attenuation, (b, r))
            loo = []
            for j in range(len(same)):
                f = same[:j] + same[j + 1 :]
                loo.append(difference("bp", f) - difference("rp", f))
            x.update(
                bp_corrected=b,
                rp_corrected=r,
                color=b - r,
                bp_loss=fb,
                rp_loss=fr,
                field_color=median(v["bp"] - v["rp"] for v in same),
                field_mad=mad([v["bp"] - v["rp"] for v in same]),
                field_bluer=sum(v["bp"] - v["rp"] <= x["raw_color"] for v in same),
                loo_min=min(loo),
                loo_max=max(loo),
                longest_match_sec=max(abs(a["t"] - v["t"]) for v in same) * 86400,
            )
        rows.append(x)
    return rows


def main():
    raw = {}
    for s in csv.DictReader(Path("sources.csv").read_text().splitlines()):
        p = Path("inputs", s["id"] + ".csv")
        assert sha256(p.read_bytes()).hexdigest() == s["sha256"]
        raw[s["id"]] = load(p)
    wanted = {
        r["source_id"]
        for r in csv.DictReader(Path("field.csv").read_text().splitlines())
        if 14.5 <= float(r["phot_g_mean_mag"]) <= 16.6
    }
    assert wanted - set(raw) == {"3122970093583868544"} and len(raw) == 13
    data = Path("inputs/crowding.csv")
    assert (
        sha256(data.read_bytes()).hexdigest()
        == json.loads(Path("crowding.json").read_text())["sha256"]
    )
    crowd = {r["transit_id"]: r for r in csv.DictReader(data.read_text().splitlines())}
    assert len(crowd) == 45
    checks = []
    times = [r["t"] for r in raw[A] if r["test"]]
    for r in raw[A]:
        row = crowd.get(r["key"], {})
        for b in BANDS:
            sources = " ".join(
                v
                for k, v in row.items()
                if k.startswith(b + "_") and k.endswith("_sources") and v
            )
            assert bool(sources) == bool(r[b + "_flag"] & 4096)
            checks.append(
                {
                    "transit": r["key"],
                    "test": int(r["test"]),
                    "band": b,
                    "source_listed": int(bool(sources)),
                    "neighbor_B": int(B in sources),
                    "flag": r[b + "_flag"],
                }
            )
    emit("flags.csv", checks)
    for mask in (0, 128, 192, STRICT, STRICT + 128):
        samples = {k: scaled(r, mask, times) for k, r in raw.items()}
        rows = measure(samples)
        test = [x for x in rows if x["test"]]
        print(
            "mask",
            mask,
            "n",
            len(rows),
            "test",
            len(test),
            "matched",
            [x["controls"] for x in test],
        )
        if mask in (0, STRICT):
            columns = dict.fromkeys(max(rows, key=len), "")
            emit(
                "paired.csv" if mask == 0 else "screened.csv",
                [{**columns, **r} for r in rows],
            )
        for k in ("raw_color", "color"):
            y = [r[k] for r in rows if r["baseline"] and k in r]
            if y:
                print(
                    k,
                    "N, median, scatter, extremes",
                    len(y),
                    *(round(t, 5) for t in [median(y), mad(y), min(y), max(y)]),
                )
            for r in test:
                if k not in r:
                    continue
                print(
                    r["transit"],
                    round(r[k], 6),
                    "at least as blue",
                    sum(t <= r[k] for t in y),
                    "of",
                    len(y),
                )
        if mask == 0:
            matches = []
            for a in samples[A]:
                if a["test"]:
                    for records in samples.values():
                        for r in records:
                            if abs(a["t"] - r["t"]) * 86400 <= 10.0:
                                matches.append(
                                    dict(
                                        target_visit=a["key"],
                                        **r,
                                        color=r["bp"] - r["rp"],
                                    )
                                )
            emit("matches.csv", matches)


if __name__ == "__main__":
    main()
