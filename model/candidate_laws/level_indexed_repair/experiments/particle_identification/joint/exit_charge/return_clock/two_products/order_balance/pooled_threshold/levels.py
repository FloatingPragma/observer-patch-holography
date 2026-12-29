"""Transport the two high-catcher queries by the same sequence of local turns."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parent / "continuation.py"))
POOL = runpy.run_path(str(HERE / "acquire.py"))
S, NATIVE = POOL["S"], POOL["NATIVE"]


def run(level, width=None):
    base, ids, sites, _ = BASE["mounting"](level, width)
    ring, rim = sites[:6], sites[6:12]
    chart = (
        S.chart if level == 202 else BASE["SMALL"]["check"]["mounting"]()[0].__getitem__
    )
    paths = {}
    for i in (2, 3):
        path = [ring[i], rim[i]]
        original = [POOL["RING"][i], *POOL["PATHS"][i]]
        for last, u, v in zip(original, original[1:], original[2:]):
            turn = (S.chart(u).index(v) - S.chart(u).index(last)) % 3
            doors = chart(path[-1])
            path.append(doors[(doors.index(path[-2]) + turn) % 3])
        paths[str(i)] = path[1:]
    hand, stock = base.a.hand.copy(), base.a.stock.copy()
    for path in paths.values():
        assert len(set(path)) == len(path) and all(base.a.active[ids[u]] for u in path)
        assert chart(path[0])[int(hand[ids[path[0]]])] == path[1]
        for u, v in zip(path[1:-1], path[2:], strict=True):
            assert stock[ids[u]] == 0
            stock[ids[u]] = 1
            hand[ids[u]] = chart(u).index(v)
    observers = sorted({rim[4], *(p[-1] for p in paths.values())})
    monitored = set(ring + rim).union(*paths.values())
    for u in observers:
        monitored.add(chart(u)[int(hand[ids[u]])])
    mesh = replace(base.a, hand=hand, stock=stock)
    opening = type(base)(mesh).advance()
    assert opening.settled and not NATIVE["counts"](opening).any()
    names = {j: u for u, j in ids.items()}
    roster = {
        str(u): [
            list(chart(u)),
            [names[int(j)] for j in mesh.priority[ids[u]] if j >= 0],
        ]
        for u in monitored
    }

    def fund(bank, people):
        local = [ids[u] for u in people]
        child = S.reserve(bank, local)
        S.advance_reserved(child, local, limit=0)
        return child

    def step(bank, u):
        old = NATIVE["counts"](bank)
        code = NATIVE["mounted"](bank, [ids[u]])
        return [code, NATIVE["delta"](bank, old)]

    def price(bank, u):
        child = S.reserve(bank, [ids[u]] * 2)
        log = [step(child, u)]
        while log[-1][0] == 8:
            assert len(log) <= 2
            S.advance_reserved(child, [ids[u]], limit=0)
            log.append(step(child, u))
        return log

    cases = {}
    for name in ("science", "placed", "dark"):
        grants = {"science": [ring[3]] * 2, "placed": rim[2:4], "dark": []}[name]
        bank = fund(opening, grants)
        old = NATIVE["counts"](bank)
        bank.advance()
        assert bank.settled
        science = NATIVE["delta"](bank, old)
        gates = {}
        for key in ("", "2", "3", "23", "32"):
            child = fund(bank, rim[2:4])
            legs = [[step(child, u) for u in paths[i][:-1]] for i in key]
            gates[key] = {
                "legs": legs,
                "prices": {str(u): price(child, u) for u in observers},
            }
        cases[name] = dict(grants=list(grants), science=science, gates=gates)
    return dict(ring=ring, rim=rim, paths=paths, roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    big = run(202, 8)
    assert big == run(202, 11)
    raw = json.dumps(
        {"202": big, "1": run(1)}, sort_keys=True, separators=(",", ":")
    ).encode()
    target = HERE / "levels.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Matched-turn extractions reproduced on both Level 202 collars and the full Level 1 sphere."
    )
