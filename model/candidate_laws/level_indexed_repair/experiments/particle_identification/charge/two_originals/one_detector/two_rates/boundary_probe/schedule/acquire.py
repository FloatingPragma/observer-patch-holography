"""One prepaid source inquiry. Retain the complete native compact book at Bea."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parent / "acquire.py"))
DOSES = (*range(1, 34), 34, 35, 36, 54, 59, 60, 96)


def acquire():
    with gzip.open(HERE.parent / "books.json.gz", "rt") as f:
        previous = json.load(f)
    data = []
    for earlier in previous:
        rev = earlier["reverse"]
        origin, _ = NATIVE["OLD"]["commission"](False, rev, None, True)
        donors = sorted(map(int, set(earlier["original"]) | set(earlier["other"])))
        cases = {}
        for u in donors:
            for park in (False, True):
                caught = NATIVE["reserve"](origin, {u: 1, 36: 1})
                NATIVE["advance"](caught, [u])
                assert caught.stock[0] == 1 and caught.stock[11] == 0
                if park:
                    caught.stock[0] -= 1
                    caught.stock[caught.a.sink] += 1
                before = int(caught.debit[11] + caught.credit[11])
                trials = cases[f"{u}/{int(park)}"] = {}
                for dose in DOSES:
                    bank = NATIVE["reserve"](caught, {11: dose})
                    NATIVE["advance"](bank, [11] * dose)
                    assert bank.settled
                    trials[dose] = bank.words(11)[before:].tobytes().hex()
        data.append(dict(reverse=rev, cases=cases))
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All 3,040 prepaid native clearances reproduced on the original complete sphere."
    )
