"""Score task and closing receipts before comparing the enrolled source mixtures."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
read = runpy.run_path(str(HERE.parent / "read.py"))["read"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def check():
    new = load(HERE / "books.json.gz")
    old = load(HERE.parent / "cadence.json.gz")
    rosters = new["rosters"]
    assert rosters["162"] == old["rosters"]["162"]
    out = {}
    for delay in (8, 20):
        grids = {}
        for kind in ("source", "standard"):
            rows = []
            for dose in (0, 1, 2):
                case = new["cases"][f"{delay}/{kind}/{dose}"]
                initial = case["before"]
                got = read(initial, rosters)
                if kind == "source" and dose:
                    previous = "two-task" if dose == 2 else "one-task"
                    expected = read(old["cases"][f"{delay}/{previous}"], old["rosters"])
                    expected.subtract({(185, 162): 1})
                    assert got == +expected
                    assert initial["1940"] == ("000401" if dose == 2 else "00")
                elif not dose or dose == 1:
                    assert not got
                else:
                    assert got == Counter({(160, 167): 1, (167, 162): 1})
                assert got[417, 160] + got[1601, 160] == (
                    dose if kind == "source" else 0
                )
                cells = []
                for challenge, tape in enumerate(case["closed"]):
                    assert all(
                        tape[u].startswith(prefix) for u, prefix in initial.items()
                    )
                    contacts = read(tape, rosters)
                    word = bytes.fromhex(tape["162"])
                    credits = [
                        sorted(rosters["162"])[side - 3] for side in word if side >= 3
                    ]
                    assert contacts[185, 162] == 1 and credits[-1] == 185
                    assert credits in ([185], [167, 185])
                    outcome = int(credits[0] == 167)
                    assert contacts[167, 162] == outcome == int(dose + challenge >= 2)
                    cells.append(outcome)
                rows.append(cells)
            grids[kind] = rows
        assert grids["source"] == grids["standard"]
        blank, single, double = grids["source"]
        steady = [2 * x for x in single]
        mixed = [a + b for a, b in zip(blank, double, strict=True)]
        assert steady == [0, 2, 2] and mixed == [1, 1, 2]
        out[str(delay)] = dict(
            taskByDoseAndChallenge=grids["source"],
            twoSingles=steady,
            blankAndDouble=mixed,
        )
    assert out["8"] == out["20"]
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    result = check()
    raw = json.dumps(result, indent=2) + "\n"
    path = HERE / "readings.json"
    if opts.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print("36 controls, matched task receipts, and opposite order at two thresholds.")
