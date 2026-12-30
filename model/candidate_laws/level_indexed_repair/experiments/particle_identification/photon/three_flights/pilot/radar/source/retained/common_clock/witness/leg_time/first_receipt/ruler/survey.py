"""Purchase the common timing ruler and verify both records of every counted issue."""

from itertools import chain
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "apparatus.py"))
GUIDE = A["GUIDE"]
TRAIN = (A["F"], A["R"], A["B"])
OLD = run_path(str(HERE.parents[1] / "read.py"))
DOSES = (96, 384, 1536)


def purchases(bank, loc, sites, doses):
    """For each of the three outgoing doors, check the neighbour's incoming slot."""
    sites = sorted(set(sites))
    doors = {
        u: [
            (int(v), 3 + int(np.flatnonzero(bank.priority[v] == loc[u])[0]))
            for v in bank.near[loc[u]]
        ]
        for u in sites
    }
    cuts = {
        i: len(bank.words(i))
        for i in {loc[u] for u in sites} | {v for row in doors.values() for v, _ in row}
    }
    results = {}
    for dose in doses:
        shots = {}
        for source in sites:
            funds = {loc[source]: dose}
            copy = GUIDE["reserve"](bank, funds)
            GUIDE["advance"](copy, funds)
            assert copy.settled
            words = {i: (copy.words(i)[k:] % 8).tobytes() for i, k in cuts.items()}
            outward = []
            for u in sites:
                readings = [words[loc[u]].count(slot) for slot in range(3)]
                assert readings == [words[v].count(slot) for v, slot in doors[u]]
                outward.append(readings)
            shots[str(source)] = outward
        results[str(dose)] = shots
    return dict(sites=sites, peers=[list(A["chart"](u)) for u in sites], shots=results)


def joint(width, sector, target):
    _, _, base, loc = A["opening"](width, sector, target)
    bare = GUIDE["pulse"](base, loc, 0, True)
    path = OLD["LOCAL"]["R"]["free_path"](bare, 1950)
    assert path[-1] == 1950 and target in path and A["F"] not in path
    record = purchases(base, loc, chain(path, TRAIN), DOSES)
    record["route"] = path
    return record


def original(width):
    prep = OLD["J"]["HERE"].parent
    plain = run_path(str(prep / "acquire.py"))
    mesh, loc = plain["apparatus"](width)
    guide = OLD["load"](prep / "guide.json.gz")
    result = {}
    for sector in (2, 4):
        signal = plain["design"]["base"][sector, 1]
        bank = plain["prepare"](mesh, loc, signal, "vacant")
        path = OLD["J"]["surveyed_path"](guide[f"{sector}/1/vacant/2/0"], sector, 1)
        assert path == [1947] + signal
        entry = purchases(bank, loc, path, DOSES)
        entry["route"] = path
        result[str(sector)] = entry
    return result


def main(record):
    runs = {}
    for sector in (2, 4):
        for target in (1603, 189):
            for width in (2, 3):
                key = f"{sector}/{target}/{width}"
                runs[key] = joint(width, sector, target)
                print(key, flush=True)
    for width in (12, 13):
        for sector, entry in original(width).items():
            runs[f"original/{sector}/{width}"] = entry
    raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "purchases.json.gz"
    if record:
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(file.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for initial acquisition.")
    main(bool(sys.argv[1:]))
