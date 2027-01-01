"""Admit further funds on a named receipt after the grant at 233[5]."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "listener_native.py"))
SOURCE = run_path(str(HERE.parents[1] / "source.py"))
TEST = run_path(str(HERE / "chains.py"))
UPSTREAM = ((149, 20, 32), (186, 14, 32))


def collect(keys, doses):
    records = {}
    for arm in sorted({key.split("/")[0] for key in keys}):
        opening = SOURCE["A" if arm == "peer" else arm]
        plans = {}
        for key in keys:
            which, buyers = key.split("/")
            if which == arm:
                plans[key] = ((46, 14, 1), *((None, int(u), 1) for u in buyers.split("-")))
        for dose in doses:
            for reverse in (False, True):
                result = LAB["record"](reverse, False, (112, 81), arms={opening},
                                       transfers=plans, grant_at=(233, 5, 2), later=(dose,))
                assert result.keys() == {opening} and result[opening].keys() == plans.keys()
                for key, row in result[opening].items():
                    assert records.setdefault(key, {}).setdefault(str(dose), row) == row
            print(arm, dose, len(plans), flush=True)
    return records


def write_once(name, records):
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / name
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(name, sha256(raw).hexdigest(), flush=True)


def larger_grants():
    """Compare the two withholding rules on larger grants."""
    lab = run_path(str(HERE / "launch.py"))
    rows, *_ = lab["A"]["archive"]()
    keys = ("A/46-71", "A/12-27")
    targets = {key: n for key, _, n, _ in TEST["matched"]() if key in keys}
    doses = [(149, 20, amount) for amount in (65, 128, 257)]
    books = collect(keys, doses)
    for key in keys:
        for dose in doses:
            case = books[key][str(dose)]
            data = lab["purchase"](lab["source"](rows, key), key, case, dose)
            assert lab["comparison"](data, targets[key], dose) == (True, True)
            if key == "A/12-27":
                outside = lab["without_receiver"](data, targets[key], dose)
                assert outside == (dose[2] != 65, dose[2] != 65)
            print(key, dose, len(data[3]), flush=True)


if __name__ == "__main__":
    if __debug__ and sys.argv[1:] == ["--larger"]:
        larger_grants()
        raise SystemExit(0)
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --larger to test larger grants or --record to save missing archives.")
    write_once("launch.json.gz", collect(TEST["SIX"], ((112, 37, 2), (112, 37, 1))))
    keys = [key for key, *_ in TEST["matched"]()]
    assert len(set(keys)) == len(keys) == 48
    study = collect(keys, UPSTREAM)
    control = collect(["A/46-71"], ((149, 20, 20), (186, 14, 20)))
    study["A/46-71"].update(control["A/46-71"])
    write_once("upstream.json.gz", study)
