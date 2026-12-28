"""Rotate an equal-area shutter pattern at a fixed sector of the complete 202 star."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
FLAGS = HERE.parents[1] / "families/flags"
sys.path.insert(0, str(FLAGS))
bench = runpy.run_path(str(FLAGS / "acquire.py"))
from geometry import rotations, star, working  # noqa: E402

LEVEL, VERTEX, IMPACT = 202, 0, 1


def measure(wide):
    a, loc, ring, end = bench["apparatus"](LEVEL, VERTEX, wide, True)
    cycle, _, _ = star(LEVEL, VERTEX)
    turns = [r for r in rotations() if r[0] == 0 and r[cycle[0]] == cycle[1]]
    assert len(turns) == 1 and all(
        turns[0][v] == cycle[(i + 1) % 5] for i, v in enumerate(cycle)
    )
    archived = json.loads(gzip.decompress((FLAGS / "books-202.json.gz").read_bytes()))
    old = archived["cases"]["0/0/+/blank"]
    hub = archived["stars"]["0"]["hub"]
    source, gate = 2 * ring[0], 2 * ring[IMPACT] + 1
    neighbors = bench["neighbors"]

    def peers(u):
        return [
            2 * h + 1 - u % 2 if working(LEVEL, h) else None
            for h in neighbors(LEVEL, u // 2)
        ]

    timer = next(
        p
        for p in peers(end)
        if p is not None and str(p) not in old and p // 2 not in ring
    )
    hand = a.hand.copy()
    hand[loc(source)] = peers(source).index(gate)
    hand[loc(timer)] = peers(timer).index(end)
    styles = {
        "adjacent": (0, 1),
        "separated": (0, 2),
        "open": tuple(range(5)),
        "shut": (),
        "dark": tuple(range(5)),
    }
    cases, rosters = {}, {}
    for label, offsets in styles.items():
        for k in range(5 if label in ("adjacent", "separated") else 1):
            stock = a.stock.copy()
            stock[loc(end)] = 0
            for j, h in enumerate(ring):
                stock[loc(2 * h + 1)] = int((j - IMPACT - k) % 5 in offsets)
            cold = bench["Settlement"](replace(a, stock=stock, hand=hand)).advance()
            assert cold.settled and not (cold.debit + cold.credit).any()
            grant = [] if label == "dark" else [loc(source)]
            bank = bench["reserve"](cold, [*grant, loc(timer)])
            bench["advance_reserved"](bank, grant)
            flight = bench["words"](bank)
            if str(end) in flight:
                assert flight == old
            assert bank.debit[loc(timer)] == bank.credit[loc(timer)] == 0
            target_credit = bank.credit[loc(end)] + 1
            bench["advance_reserved"](bank, [loc(timer)], limit=0)
            for _ in range(2):
                bank.advance(limit=1)
                if bank.credit[loc(end)] == target_credit:
                    break
            assert bank.credit[loc(end)] == target_credit and bank.debit[loc(end)] == 0
            after = bench["words"](bank)
            close = {
                s: t[len(flight.get(s, "")) :]
                for s, t in after.items()
                if t != flight.get(s, "")
            }
            assert set(close) == {str(end), str(timer)}
            cases[f"{label}/{k}"] = dict(flight=flight, close=close)
            rosters.update({s: peers(int(s)) for s in after})
    return dict(
        source=source,
        gate=gate,
        hub=hub,
        receiver=end,
        pilot=timer,
        cycle=cycle,
        ring=ring,
        turn=turns[0],
        rosters=rosters,
        cases=cases,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = measure(False)
    assert data == measure(True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("13 Level 202 shutter and control settings match across both collars.")
