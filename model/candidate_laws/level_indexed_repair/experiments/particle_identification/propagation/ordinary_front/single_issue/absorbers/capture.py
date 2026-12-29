"""Two vacant traps and independent paid witnesses on the ordinary Level 202 graph."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent.parent / "work/acquire.py"))
S, F = 158, 155
ROUTES = (
    (F, 148, 243, 246, 245, 202, 219, 222, 221, 196, 387, 390),
    (F, 138, 143, 136, 1553, 1648, 1655, 1652, 1659, 1642, 1647, 1640),
)
TARGET = (390, 1640)
WATCH = (385, 1577)
PILOT = (192, 1582)
from continuation import reserve, advance_reserved  # noqa: E402


def take(level=202):
    op = BASE["prepare"](level)
    ids = {2 * h + i: 2 * j + i for j, h in enumerate(op.names) for i in (0, 1)}
    if level == 202:
        assert ids[S] == op.sources[0]
    use = set((S, *WATCH, *PILOT)).union(*ROUTES)
    assert set(ROUTES[0]) & set(ROUTES[1]) == {F}
    assert not {ids[u] for u in use}.intersection(op.sources[1:])

    def name(i):
        return 2 * op.names[i // 2] + int(i) % 2 if 0 <= i < op.sink else None

    rosters = {
        u: ([name(j) for j in op.near[ids[u]]], [name(j) for j in op.priority[ids[u]]])
        for u in use
    }
    base_hand = op.hand.copy()
    for route in (
        (S, F),
        *(r[1:] for r in ROUTES),
        *zip(TARGET, WATCH),
        *zip(PILOT, WATCH),
    ):
        for u, v in zip(route, route[1:]):
            base_hand[ids[u]] = rosters[u][0].index(v)
    results = {}
    for toward, extra in ((148, 0), (138, 0), (138, 1)):
        for source in (0, 1):
            for bit in (0, 1):
                hand = base_hand.copy()
                hand[ids[F]] = rosters[F][0].index(toward)
                stock = op.active.astype(np.int32)
                for u in (*TARGET, *WATCH):
                    stock[ids[u]] = 0
                stock[ids[F]] += extra
                mask = op.mask.copy()
                mask[op.sources[0]] = 0
                mask[ids[S]] = bit
                bank = BASE["Settlement"](
                    replace(op, stock=stock, hand=hand, mask=mask)
                )
                funds = [ids[S]] * source
                bank = reserve(bank, funds)
                advance_reserved(bank, funds, limit=0)
                old = np.zeros_like(bank.credit)
                events = {}
                while not bank.settled:
                    bank.advance(limit=1)
                    new = bank.credit + bank.debit
                    for j in np.flatnonzero(new != old):
                        u = name(j)
                        assert u in use
                        events.setdefault(u, []).append(
                            [
                                int(bank.progress[0]),
                                bank.words(j)[old[j] : new[j]].tobytes().hex(),
                            ]
                        )
                    old = new
                assert not bank.stock[-1] and bank.debit.sum() == bank.credit.sum()
                jobs = {}
                for bid in (0, 1, 2):
                    offer = [ids[u] for u in TARGET for _ in range(bid)]
                    clock = [ids[u] for u in PILOT]
                    child = reserve(bank, offer + clock)
                    advance_reserved(child, offer, limit=0)
                    targets = [BASE["pay"](child, ids[u]) for u in TARGET]
                    advance_reserved(child, clock, limit=0)
                    closes = [BASE["pay"](child, ids[u]) for u in PILOT]
                    assert all(closes)
                    logs = {}
                    for j in np.flatnonzero(child.credit + child.debit != old):
                        u = name(j)
                        assert u in (*TARGET, *WATCH, *PILOT)
                        logs[u] = child.words(j)[old[j] :].tobytes().hex()
                    jobs[bid] = dict(tickets=targets, close=closes, books=logs)
                results[f"{toward}/{extra}/{source}/{bit}"] = dict(
                    science=events, jobs=jobs
                )
    return dict(rows=results, roster=rosters)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record writes a missing archive.")
    data = take()
    file = HERE / "books.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "All twelve full native clearances and 36 jointly priced, closed work tests reproduced."
    )
