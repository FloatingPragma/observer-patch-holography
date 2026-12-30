"""Reacquire point launches across an occupied or vacant barrier by ordinary service."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
args = sys.argv[1:]
GUIDE = HERE.parent
BASE = run_path(str(GUIDE / "acquire.py"))
PRICE = run_path(str(GUIDE.parent / "local_work/acquire.py"))
SOURCE = 19


def buy(b, u):
    child = BASE["reserve"](b, {u: 2})
    cut = child.debit + child.credit
    extra = 0
    while PRICE["mounted"](child, [u]) == 8:
        assert extra < 2 and np.array_equal(cut, child.credit + child.debit)
        BASE["advance_reserved"](child, [u], limit=0)
        extra += 1
    assert (child.debit + child.credit - cut).sum() == 2
    return {"price": extra, "words": PRICE["words"](child, cut)}


def acquire(level):
    data = json.loads(gzip.decompress((GUIDE / f"level{level}.json.gz").read_bytes()))
    m = BASE["prepare"](level, placement=1)
    pos, side = BASE["GUIDE"](m)
    assert list(pos) == data["sites"][:31]
    pocket = side[19][0]
    near = pos[19]
    remote = pos[19 - (2 if level == 3 else 3)]
    barrier = pos[19 - (1 if level == 3 else 2)]
    leaf = side[pos.index(barrier)][0]
    wrong = next(int(v) for v in m.near[leaf] if v != barrier)
    spectator = side[26][0]
    workers = pos + [side[11][0], pocket]
    assert leaf not in workers and wrong not in workers
    roster = set()
    cases = {}
    hands = np.zeros_like(m.hand)
    hands[data["sites"]] = data["hands"]
    measured = set()
    library = {}
    books = []

    def pack(b):
        raw = PRICE["words"](b)
        key = tuple(raw.items())
        if key not in library:
            library[key] = len(books)
            books.append(raw)
        roster.update(map(int, raw))
        return library[key]

    def run_one(arm, with_prices):
        live = arm not in ("closed", "closedReturn")
        restore = arm in ("return", "closedReturn")
        obstruct = arm == "misdirect"
        stocks = np.zeros_like(m.stock)
        stocks[workers] = 1
        if not live:
            stocks[pocket] = 0
        if restore or obstruct:
            stocks[leaf] = 1
        if arm == "spectator":
            stocks[spectator] = 1
        h = hands.copy()
        if restore or obstruct:
            h[leaf] = list(m.near[leaf]).index(wrong if obstruct else barrier)
        # The unit at the source in its ordinary preparation is the first
        # deposit. House it independently as an actual local grant.
        stocks[near] = 0
        b = BASE["Settlement"](
            replace(m, stock=stocks, hand=h, mask=np.zeros_like(m.mask))
        ).advance()
        b = BASE["reserve"](b, {near: 2})
        BASE["advance_reserved"](b, [near], limit=0)
        assert b.stock[near] == 1 and not b.debit.any()
        if arm == "blank":
            b.advance()
            return (pack(b), False, None)
        cuts = {}
        if with_prices:
            ready = BASE["reserve"](b, [])
            cuts["resident"] = {str(near): buy(b, near)}
        BASE["advance_reserved"](b, [near], limit=0)
        if with_prices:
            cuts["released"] = {str(near): buy(b, near)}
        if not with_prices:
            b.advance()
            return pack(b), False, None
        trajectory = [near]
        for _ in range(180):
            before = b.debit.copy()
            b.advance(limit=1)
            changed = np.flatnonzero(b.debit != before)
            assert len(changed) <= 1
            if len(changed):
                u = int(changed[0])
                v = int(m.near[u, int(b.words(u)[-1])])
                assert trajectory[-1] == u
                trajectory.append(v)
                if v == remote and "apart" not in cuts:
                    cuts["apart"] = {str(w): buy(b, w) for w in (near, remote)}
                if v == near and "apart" in cuts and "reattach" not in cuts:
                    cuts["reattach"] = {str(w): buy(b, w) for w in (near, remote)}
            if b.settled:
                break
        assert b.settled
        if "reattach" in cuts:
            end = trajectory[-1]
            cuts["final"] = {str(w): buy(b, w) for w in (near, remote, end)}
            cuts["beforeExit"] = {str(end): buy(ready, end)}
        return pack(b), "reattach" in cuts, cuts

    for number, index in enumerate(data["cases"]["4/pulse+4"]["flights"], start=1):
        if number > 2112:
            break
        source = data["books"][index]
        if number <= 64 or number >= 2049:
            record = {}
            for arm in (
                "open",
                "closed",
                "return",
                "closedReturn",
                "spectator",
                "misdirect",
                "blank",
            ):
                trial = run_one(arm, False)
                record[arm] = trial[0]
                if arm == "open":
                    expected = {str(data["sites"][u]): w for u, w in source}
                    assert books[trial[0]] == expected
                if (
                    arm in ("return", "closedReturn")
                    and number >= 2049
                    and arm not in measured
                ):
                    repeat, yes, cut = run_one(arm, True)
                    assert repeat == trial[0]
                    if yes:
                        record[arm + "Costs"] = cut
                        measured.add(arm)
                        for prices in cut.values():
                            for report in prices.values():
                                roster.update(map(int, report["words"]))
            cases[str(number)] = record
        for u, w in source:
            i = data["sites"][u]
            em = [a for a in bytes.fromhex(w) if a < 3]
            if em:
                assert em[0] == hands[i]
                hands[i] = (hands[i] + len(em)) % 3
    roster.update(workers + [leaf, wrong, spectator])
    chart = {
        str(i): [m.near[i].tolist(), m.priority[i].tolist()] for i in sorted(roster)
    }
    return dict(
        source=near,
        pocket=pocket,
        leftPocket=side[11][0],
        remote=remote,
        barrier=barrier,
        leaf=leaf,
        wrong=wrong,
        spectator=spectator,
        path=pos,
        chart=chart,
        books=books,
        cases=cases,
    )


if __name__ == "__main__":
    assert __debug__ and args in ([], ["--record"])
    raw = json.dumps(
        {str(level): acquire(level) for level in (3, 202)},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    archive = HERE / "books.json.gz"
    if args and not archive.exists():
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
