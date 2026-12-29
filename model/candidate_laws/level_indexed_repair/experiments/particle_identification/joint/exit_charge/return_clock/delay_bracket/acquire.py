"""Put independently paid clock marks around the first middle-station issue."""

from dataclasses import replace
import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
PRIOR, RING, RIM, S = (LAB[k] for k in ("PRIOR", "RING", "RIM", "S"))
SERVICE = PRIOR["RING_LAB"]["ring_lab"]["lab"]
ARMS = {
    "bare": ("A", "B"),
    "bracket": ("M", "A", "M", "M", "B", "M"),
    "late": ("A", "B", "M", "M", "M", "M"),
    "pilot-only": ("M", "-", "M", "M", "B", "M"),
    "blank": ("-", "B"),
}


def acquire(width):
    mesh, ids, stock = PRIOR["apparatus"](width)
    result, roster = {}, {}

    def local_words(b, start):
        records = SERVICE["delta"](b, start)
        for u in map(int, records):
            peers = S.chart(u)
            incoming = [
                2 * mesh.names[k // 2] + int(k % 2)
                for k in mesh.priority[ids[u]]
                if k >= 0
            ]
            assert all(v in peers for v in incoming)
            assert roster.setdefault(str(u), [list(peers), incoming]) == [
                list(peers),
                incoming,
            ]
        return records

    def pay(b, h, *, optional=False):
        start = SERVICE["counts"](b)
        code = SERVICE["mounted"](b, [ids[h]])
        if code != 0 and not (optional and code == 8):
            raise RuntimeError(f"Native payment at {h} returned {code}")
        return local_words(b, start)

    def price(b, middle, pilot):
        test = S.reserve(b, {ids[pilot]: 4})
        S.advance_reserved(test, {ids[pilot]: 4}, limit=0)
        attempts = [pay(test, middle, optional=True) for _ in range(5)]
        closer = [pay(test, pilot) for _ in range(3)]
        return {"attempts": attempts, "close": closer}

    for i in (0, 3):
        source, middle, tip = RING[i : i + 3]
        pilot = RIM[i + 1]
        driver = S.chart(pilot)[0]
        assert middle == S.chart(pilot)[2]
        for route in ("return", "divert"):
            hand = np.zeros_like(mesh.hand)
            for j, u in enumerate(RING):
                aim = RING[(j + (1 if j % 3 < 2 else -1)) % 6]
                if j == i + 2 and route == "divert":
                    aim = RIM[j]
                hand[ids[u]] = S.chart(u).index(aim)
            opening = S.Settlement(replace(mesh, hand=hand, stock=stock)).advance()
            assert opening.settled and not SERVICE["counts"](opening).any()
            for name, plan in ARMS.items():
                marks = plan.count("M")
                budget = {}
                if "A" in plan:
                    budget[ids[source]] = 1
                if marks:
                    budget[ids[driver]] = 4 + 3 * (marks - 1)
                    budget[ids[pilot]] = 3 + 2 * (marks - 1)
                b = S.reserve(opening, budget)
                stages, n = [], 0
                for step in plan:
                    if step == "A":
                        S.advance_reserved(b, {ids[source]: 1}, limit=0)
                        stages.append(["A", [pay(b, source)]])
                    if step == "M":
                        funds = {
                            ids[driver]: 4 if not n else 3,
                            ids[pilot]: 3 if not n else 2,
                        }
                        S.advance_reserved(b, funds, limit=0)
                        stages.append(
                            [
                                "M",
                                [pay(b, driver) for _ in range(3)]
                                + [pay(b, pilot) for _ in range(3)],
                            ]
                        )
                        n += 1
                    if step == "B":
                        issue = pay(b, middle, optional=True)
                        stages.append(["B", [issue]])
                        assay = price(b, middle, pilot)
                assert not b.remaining
                finish = []
                if issue:
                    finish.append(pay(b, tip))
                    if route == "return":
                        finish.append(pay(b, middle))
                result[f"{i}/{route}/{name}"] = dict(
                    stages=stages, assay=assay, finish=finish
                )
    return dict(ring=list(RING), rim=list(RIM), roster=roster, arms=result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    data = acquire(3)
    assert acquire(6) == data
    target = HERE / "books.json.gz"
    if args.record:
        with target.open("xb") as out:
            out.write(
                gzip.compress(
                    json.dumps(data, sort_keys=True, separators=(",", ":")).encode(),
                    mtime=0,
                )
            )
    assert data == json.loads(gzip.decompress(target.read_bytes()))
    print(
        "Reproduced four science paths and all 20 marked, unmarked and source-off preparations on both collars."
    )
