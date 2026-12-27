import json

from change import groups
from phot import Path, np, table, write


def compile_data():
    grid = table("epochs_used.csv")
    stars = table("widefield.csv")
    tests = table("field_changes.csv")
    pl = []
    frames = []
    for i, exps in enumerate(groups, 1):
        rows = [r for r in grid if r["group"] == str(i) and r["radius"] == "4"]
        events = [r for r in rows if r["role"] == "test"]
        field = [r for r in tests if r["group"] == str(i) and r["radius"] == "4"]
        columns = [int(r["exp"]) for r in rows]
        mask = np.arange(len(rows)) < len(events)
        f = np.array(
            [
                [
                    next(
                        float(s["flux4"])
                        for s in stars
                        if s["exp"] == str(exp) and s["sid"] == v["sid"]
                    )
                    for exp in columns
                ]
                for v in field
            ]
        )
        f = f / np.median(f[:, ~mask], axis=1)[:, None]
        curves = []
        for j, v in enumerate(field):
            norm = f[j, :] / np.median(np.delete(f, j, axis=0), axis=0)
            norm = norm / np.median(norm[~mask])
            curves.append(list(norm[mask]))
            for exp, y in zip(columns, norm, strict=True):
                frames.append({"group": i, "sid": v["sid"], "exp": exp, "relative": y})
        target = {k: [float(r[k]) for r in events] for k in ("CD", "wide", "C", "D")}
        when = [r["utc"] for r in events]
        minutes = [float(r["hours"]) * 60 for r in events]
        pl.append(
            {
                "id": i,
                "utc": when,
                "model": minutes,
                "exposures": columns[: len(events)],
                "curves": curves,
                "values": target,
            }
        )
        print(
            i,
            "median baseline %, between endpoints %",
            np.round(np.array(target["CD"]) * 100, 1),
            round((target["CD"][-1] / target["CD"][0] - 1) * 100, 2),
        )
    Path("data.json").write_text(
        json.dumps(pl, allow_nan=False, separators=(",", ":")) + "\n"
    )
    write("tracks.csv", frames)


if __name__ == "__main__":
    compile_data()
