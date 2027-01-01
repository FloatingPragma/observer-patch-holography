"""Matched registrations. The signed controls are stored separately from the readings."""

from gzip import compress, decompress
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "acquire.py"))
L = M["A"]["L"]
S = M["S"]


def acquire():
    old = json.loads(decompress((HERE.parent / "phase.json.gz").read_bytes()))
    readings = {}
    fresh = {}
    for category in ("pair", "test", "panel"):
        orders = {}
        if category == "panel":
            for x, y in product(range(4, 11), repeat=2):
                orders[f"{x}-{y}"] = ((46, 14, 1), (None, 31, x - 7), (None, 50, y - 7))
        else:
            for x, y in ((31, 50), (50, 31)):
                base = ((46, 14, 1), (x, y, 1))
                if category == "test":
                    for u, v in permutations(M["EXTRA"], 2):
                        orders[f"{x}-{y}-{u}-{v}"] = (*base, (u, v, 1))
                else:
                    orders[f"{x}-{y}"] = base
        arms = (S["A"],) if category == "pair" else (S["A"], S["B"])
        # Use just the registered observer's incoming tape for the inference.
        # Compare every contact and the discarded target marks in native replay.
        for buyer, watcher in ((31, 14), (31, 46), (50, 73), (50, 77)):
            readers = (watcher, buyer) if buyer == 31 else (buyer, watcher)

            def execute(reverse):
                return L["record"](
                    reverse, False, readers=readers, transfers=orders, arms=arms
                )

            raw = execute(False)
            assert raw == execute(True)
            for arm, sets in raw.items():
                for label, record in sets.items():
                    front = record.pop("front")
                    if category == "panel":
                        assert (
                            fresh.setdefault(arm, {}).setdefault(label, record)
                            == record
                        )
                    else:
                        ref = old[category][arm][label]
                        assert ref == dict(record, front=ref["front"])
                        if watcher == 46:
                            assert front == ref["front"]["46"]
                    readings.setdefault(category, {}).setdefault(arm, {}).setdefault(
                        label, {}
                    )[str(watcher)] = front[str(watcher)]
            print(category, watcher, len(orders) * len(arms), flush=True)
    return dict(books=fresh, marks=readings)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    results = acquire()
    for name, value in results.items():
        raw = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
        file = HERE / (name + ".json.gz")
        if sys.argv[1:]:
            with file.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(file.read_bytes()) == raw
    print("Four registrations in two traversals agree on every signed entry.")
