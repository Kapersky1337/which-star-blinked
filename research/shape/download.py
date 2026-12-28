from pathlib import Path
import csv, hashlib, subprocess, concurrent.futures

base = Path("inputs")
base.mkdir(exist_ok=True)


def fetch(row):
    k, source = row
    path = base / (k + ".csv")
    url = f"https://gea.esac.esa.int/data-server/data?ID={source}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_IMAGE&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=csv"
    if not path.exists():
        data = subprocess.check_output(
            [
                "curl",
                "-fLsS",
                "--retry",
                "1",
                "--max-time",
                "120",
                "--max-filesize",
                "5000000",
                url,
            ]
        )
        if not data.startswith(b"solution_id,source_id"):
            raise ValueError("check data server")
        path.write_bytes(data)
    with path.open() as f:
        records = list(csv.DictReader(f))
    assert {r["source_id"] for r in records} == {source}
    print(k, len(records), sum(r["g_class"] == "2" for r in records), flush=True)
    return [k, source, url, hashlib.sha256(path.read_bytes()).hexdigest()]


if __name__ == "__main__":
    with Path("field.csv").open() as f:
        rows = [(r["key"], r["source_id"]) for r in csv.DictReader(f)]
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        data = list(pool.map(fetch, rows))
    path = Path("sources.csv")
    if path.exists():
        assert list(csv.reader(path.open()))[1:] == data
    else:
        with path.open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["key", "source_id", "url", "sha256"])
            writer.writerows(data)
