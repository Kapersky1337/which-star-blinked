"""Use the pre-existing apertures on the requested science cutouts."""

import csv
import hashlib
import math
from pathlib import Path

from astropy.io import fits

from photometry import reduce_frame
from select_images import rows


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ratio(m, names="CDE"):
    return len(names) / sum(10 ** (0.4 * (float(m["A"]) - float(m[k]))) for k in names)


def process(r, p):
    h = fits.getheader(p)
    for k in ["expid", "ccdid", "qid"]:
        if int(h[k.upper()]) != int(r[k]):
            raise RuntimeError(k + " mismatch " + str(p))
    if h["FILTER"] != "ZTF_" + r["filtercode"][1]:
        raise RuntimeError("filter mismatch")
    out = {
        k: r[k]
        for k in [
            "expid",
            "filtercode",
            "field",
            "obsdate",
            "infobits",
            "kind",
            "known",
            "deep_h",
            "shallow_h",
            "seeing",
        ]
    }
    out["sha256"] = digest(p)
    out["header_infobits"] = int(h["INFOBITS"])
    out["status"] = "failed"
    try:
        m, s, _ = reduce_frame(p)
    except ValueError as err:
        out["issue"] = str(err)
        return out
    out["mid_utc"] = m["mid_utc"]
    out["issue"] = ",".join(
        m["flags"] + [k + "." + a for k in "ACDE" for a in s[k]["flags"]]
    )
    out["B"] = ",".join(s["B"]["flags"])
    for name in ["AC", "AD", "AE", "CD", "CE", "DE"]:
        if name in m:
            out[name] = m[name]
    if out["issue"]:
        return out
    out["status"] = (
        "primary"
        if r["infobits"] == "0" and not out["header_infobits"]
        else "secondary"
    )
    for k in "ACDE":
        out["counts_" + k] = s[k]["flux"]
        out["err_" + k] = s[k]["flux_err"]
    t = sum(s[k]["flux"] for k in "CDE")
    out["Q"] = 3 * s["A"]["flux"] / t
    out["error"] = out["Q"] * math.sqrt(
        (s["A"]["flux_err"] / s["A"]["flux"]) ** 2
        + sum(s[k]["flux_err"] ** 2 for k in "CDE") / t**2
    )
    for sub in ["small", "main", "large"]:
        a = {k: s[k]["m_" + sub] for k in "ACDE"}
        out[sub] = ratio(a)
    assert abs(out["main"] - out["Q"]) < 1e-9
    return out


def save(data, path):
    if not data:
        return
    fields = list(dict.fromkeys(k for r in data for k in r))
    with open(path, "w") as f:
        w = csv.DictWriter(f, fields)
        w.writeheader()
        w.writerows(data)


def main():
    data = []
    for r in rows("queue.csv"):
        k = r["expid"]
        p = Path("cutouts") / (k + ".fits")
        if not p.exists():
            continue
        out = process(r, p)
        data.append(out)
        if r["kind"] != "other" or out.get("Q", 2) < 1:
            print(
                k,
                r["filtercode"],
                r["obsdate"][:10],
                r["kind"],
                out["status"],
                out["issue"][:90],
                round(out.get("Q", -1), 4),
                round(out.get("error", -1), 4),
            )
    save(data, "measurements.csv")
    print("measured", len(data))


if __name__ == "__main__":
    main()
