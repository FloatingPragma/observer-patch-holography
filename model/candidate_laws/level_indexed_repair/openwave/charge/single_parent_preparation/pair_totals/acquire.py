"""Make independently funded first-job offers to the six catchers after each release."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "acquire.py"))
S, RING, RIM, LAB = (PREP[k] for k in ("S", "RING", "RIM", "LAB"))
NATIVE = LAB["NATIVE"]
OPENINGS = (
    "112000",
    "022000",
    "002000",
    "222112",
    "222021",
    "222011",
    "122020",
    "122002",
    "122001",
    "012020",
    "012002",
    "012001",
    "002020",
    "002002",
    "002001",
)
PANELS = {"all": tuple(range(6)), "even": (0, 2, 4), "odd": (1, 3, 5)}


def offer(bank, ids, panel):
    grants = [ids[RIM[i]] for i in panel]
    probe = S.reserve(bank, grants)
    S.advance_reserved(probe, grants, limit=0)
    start = NATIVE["counts"](probe)
    answers = [NATIVE["mounted"](probe, [u]) for u in grants]
    assert all(status in (0, 8) for status in answers)
    return [answers, NATIVE["delta"](probe, start)]


def acquire(width):
    mesh, ids, stock = PREP["MOUNT"]["apparatus"](width)
    results, alternate = [], []
    for mode in (0, 1):
        priority = mesh.priority
        if mode:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        seen = set()
        rows, solo = {}, {}
        for key in OPENINGS:
            hands = np.zeros_like(mesh.hand)
            hands[[ids[u] for u in RING]] = tuple(map(int, key))
            cold = S.Settlement(
                replace(mesh, stock=stock, hand=hands, priority=priority)
            ).advance()
            assert cold.settled and not NATIVE["counts"](cold).any()
            preps = {}
            for count in (2, 1, 0):
                funds = [ids[RING[2]]] * count
                bank = S.reserve(cold, funds)
                S.advance_reserved(bank, funds)
                assert bank.settled and not bank.stock[mesh.sink]
                flight = NATIVE["delta"](bank, NATIVE["counts"](cold))
                jobs = {name: offer(bank, ids, panel) for name, panel in PANELS.items()}
                for _, pages in jobs.values():
                    seen.update(pages)
                preps[str(count)] = {"flight": flight, "jobs": jobs}
            rows[key] = preps
            # Endpoint pairs containing the direct door use a C reference
            # when needed. The other selected disjoint comparison uses door B.
            joint_destinations = {u for u in RIM if str(u) in preps["2"]["flight"]}
            door = 1 if RIM[2] in joint_destinations else 0
            control_hand = hands.copy()
            control_hand[ids[RING[2]]] = door
            single_start = S.Settlement(
                replace(mesh, stock=stock, hand=control_hand, priority=priority)
            ).advance()
            assert single_start.settled and not NATIVE["counts"](single_start).any()
            fund = [ids[RING[2]]]
            other = S.reserve(single_start, fund)
            S.advance_reserved(other, fund)
            assert other.settled and not other.stock[mesh.sink]
            solo[key] = {
                "arm": "C" if door == 1 else "B",
                "flight": NATIVE["delta"](other, NATIVE["counts"](single_start)),
                "all": offer(other, ids, PANELS["all"]),
            }
        names = {v: k for k, v in ids.items()}
        roster = {}
        for k in seen:
            i = ids[int(k)]
            roster[k] = [
                [names.get(int(v)) for v in row[i]] for row in (mesh.near, priority)
            ]
        results.append({"rows": rows, "roster": roster})
        alternate.append(solo)
    return results, alternate


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(3)
    assert data == acquire(6)
    for name, result in zip(
        ("offers.json.gz", "alternatives.json.gz"), data, strict=True
    ):
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / name
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both physical collars reproduce all 15 pair preparations and their single and blank controls."
    )
