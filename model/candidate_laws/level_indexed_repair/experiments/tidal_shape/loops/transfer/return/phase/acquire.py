"""Additional 31 registrations and buyer transfers on the unchanged q97 settlement."""

import gzip
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
S = A["S"]
EXTRA = (0, 25, 27, 29, 44, 71)


def acquire():
    originals = json.loads(
        gzip.decompress((HERE.parent / "returns.json.gz").read_bytes())
    )[S["A"]]
    saved = {}
    for which in ("pair", "turn", "test"):
        orders = {}
        for x, y in ((31, 50), (50, 31)):
            base = ((46, 14, 1), (x, y, 1))
            if which == "test":
                for u, v in permutations(EXTRA, 2):
                    orders[f"{x}-{y}-{u}-{v}"] = (*base, (u, v, 1))
            else:
                orders[f"{x}-{y}"] = base
        arms = (S["A"], S["B"]) if which == "test" else (S["A"],)
        result = {}
        for station in (46, 12):

            def run(reverse):
                return A["L"]["record"](
                    reverse,
                    False,
                    readers=(station, 31),
                    transfers=orders,
                    arms=arms,
                    turn=(31,) if which == "turn" else (),
                )

            raw = run(False)
            assert raw == run(True)
            for arm, sets in raw.items():
                for label, record in sets.items():
                    front = record.pop("front")
                    if which != "test":
                        old = originals["1-" + label]
                        assert old["words"] == {
                            **record["words"],
                            "31": old["words"]["31"],
                        }
                        if which == "pair":
                            assert old["words"] == record["words"]
                    row = result.setdefault(arm, {}).setdefault(
                        label, dict(record, front={})
                    )
                    assert row == dict(record, front=row["front"])
                    row["front"][str(station)] = front
            print(which, station, len(arms) * len(orders))
        saved[which] = result
    return json.dumps(saved, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    raw = acquire()
    p = HERE / "phase.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("Both service orders and both registrations agree on every signed book")
