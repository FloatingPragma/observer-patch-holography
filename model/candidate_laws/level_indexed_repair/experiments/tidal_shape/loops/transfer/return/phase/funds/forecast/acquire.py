"""Calibrate on an overfunded purchase, then register four passive copies."""

import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
S, L = A["S"], A["L"]
ARMS = S["A"], S["B"]


def acquire(transfer=False):
    out = {}
    all_high = tuple(
        (None, v, 5) for v in (0, 5, 12, 14, 25, 27, 29, 31, 44, 46, 50, 71)
    )
    orders = {
        f"{x}-{y}": ((14, 46, 1), (None, 31, x - 7), (None, 50, y - 7))
        for x, y in product(range(3, 12), repeat=2)
    }
    lead = [((14, 31), {"high": all_high})]
    if transfer:
        orders = {k: (*moves, (0, 25, 1)) for k, moves in orders.items()}
        lead = []
    for readers, tests in lead + [
        (pair, orders) for pair in ((14, 31), (46, 31), (50, 73), (50, 77))
    ]:

        def run(rev):
            return L["record"](rev, False, readers=readers, transfers=tests, arms=ARMS)

        data = run(False)
        assert data == run(True)
        v = next(x for x in readers if x not in (31, 50))
        for arm, cases in data.items():
            for label, trial in cases.items():
                marks = trial.pop("front")[str(v)]
                entry = out.setdefault(arm, {}).setdefault(label, dict(trial, front={}))
                assert entry == dict(trial, front=entry["front"])
                entry["front"][str(v)] = marks
        print(v, len(tests) * 2, "both service orders agree", flush=True)
    if transfer:
        return out
    # Obtain the missing passive marks for the old discrepancy separately.
    prior = json.loads(gzip.decompress((HERE.parent / "fresh.json.gz").read_bytes()))[
        S["A"]
    ]
    for v in (73, 77):

        def repeat(rev):
            return L["record"](
                rev,
                False,
                readers=(50, v),
                transfers={
                    f"10-{y}": ((None, 31, 3), (None, 50, y - 7)) for y in (6, 7)
                },
                arms=(S["A"],),
            )[S["A"]]

        rows = repeat(False)
        assert rows == repeat(True)
        for label, record in rows.items():
            front = record.pop("front")
            assert dict(record, front=prior[label]["front"]) == prior[label]
            out.setdefault("earlier", {}).setdefault(label, {})[str(v)] = front[str(v)]
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    old = json.loads(acquire())
    two = old.pop("earlier")
    for name, result in (
        ("orders", old),
        ("earlier", two),
        ("transfer", acquire(True)),
    ):
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        file = HERE / (name + ".json.gz")
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
    print("Calibrations and both panels agree.")
