"""Reacquire the three changes of rate and the collector control on v0.1."""

from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
G = run_path(str(HERE / "grants.py"))
HOME, PAYERS = G["HOME"], G["PAYERS"]
np = A["np"]


def settle(a):
    b = A["Settlement"](a).advance()
    r = A["Settlement"](a).advance(reverse=True)
    assert b.settled and r.settled and b.fingerprint() == r.fingerprint()
    return b


def survey(a, near):
    arms = {}
    for tag, field, grants in G["changes"](near):
        stock = a.stock.copy()
        for u, delta in grants.items():
            assert delta >= 0
            stock[u] += delta
        assert stock.sum() == 10824
        b = settle(replace(a, stock=stock))
        # Read all paid doors from the books, including those to collection.
        counts = {u: np.bincount(b.words(u) & 7, minlength=6)[:3] for u in near}
        if tag == "base":
            base = counts
        for u, totals in counts.items():
            assert (totals-base[u] == field.get(u, 0)).all()
        arms[tag] = dict(digest=b.fingerprint(), words={
            u: bytes(b.words(u)).hex() for u in (HOME, *PAYERS)
        })
    return arms


def exterior(b, near):
    books = {}
    for u in near:
        if u != 275:
            books[u] = bytes(b.words(u))
    h = sha256()
    for u, data in books.items():
        h.update(u.to_bytes(4, "big"))
        h.update(len(data).to_bytes(8, "big"))
        h.update(data)
    return books, h.hexdigest()


def collector(a, near):
    assert near[275] == [284, a.sink, 524]
    assert 275 != a.bea
    cases = {}
    for tag, door, extra in (("after", 2, 0), ("both", 1, 1),
                             ("turn", 1, 0), ("unit", 2, 1)):
        hand, stock = a.hand.copy(), a.stock.copy()
        hand[275] = door
        stock[275] += extra
        b = settle(replace(a, stock=stock, hand=hand))
        books, digest = exterior(b, near)
        if tag == "after":
            reference = books
        changed = sum(data != reference[u] for u, data in books.items())
        if tag == "both":
            assert not changed
        cases[tag] = dict(digest=b.fingerprint(), exterior=digest, changed=changed,
                          words={h: bytes(b.words(h)).hex() for h in (275, 284, 524)})
    return cases


def capture():
    assert A["VERSION"] == "level_indexed_repair/0.1"
    for seed in (46021, 47017):
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
            near = {u: a.near[u].tolist() for u in range(a.sink) if a.active[u]}
            assert len(near) == 2550
            arms = survey(a, near)
            control = collector(a, near)
            print(seed, flip, {k: v["changed"] for k, v in control.items()}, flush=True)
            yield dict(seed=seed, reverse=flip, arms=arms, control=control, roster={
                h: [near[h], a.priority[h].tolist()] for h in (HOME, *PAYERS, 275, 284, 524)
            })


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "rates.json.gz", list(capture()), bool(sys.argv[1:]))
