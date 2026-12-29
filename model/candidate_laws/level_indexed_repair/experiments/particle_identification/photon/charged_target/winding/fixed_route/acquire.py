"""Select a local marker after the fixed, positively travelling surplus has arrived."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "acquire.py"))
SOURCE, LAB = W["SOURCE"], W["LAB"]
RING = W["RING"]
L, X, D = W["L"], W["X"], W["D"]
RUN = W["itinerary"](1)
BRIGHT, DARK, S = 33360898, 33360900, 33360903
PREP = (
    BRIGHT,
    33360921,
    33360908,
    32674323,
    32674332,
    32674309,
    32674310,
    32674307,
    32676868,
    W["P"],
    RING[0],
)
SIDES = {
    name: (u, S, RING[4], RING[3], RING[2])
    for name, u in (("early", BRIGHT), ("late", DARK))
}
WATCHED = sorted(set(PREP) | set(RUN) | set(SIDES["early"]) | set(SIDES["late"]) | {L})


def run(width, turn, case):
    mount, ids, starts = SOURCE["DRIVE"]["mount"](width, turn, case, "V-first")
    authentic, _ = SOURCE["flight"](width, turn, case, X, assay=False)
    addr = {i: u for u, i in ids.items()}
    hand, stock, mask = mount.hand.copy(), mount.stock.copy(), mount.mask.copy()
    assert all(
        int(authentic.credit[ids[u]] + authentic.debit[ids[u]]) == 0
        for u in WATCHED
        if u != X
    )
    for path in (RUN + (L,), SIDES["early"], SIDES["late"], PREP, (D, X)):
        for u, v in zip(path, path[1:]):
            hand[ids[u]] = W["NEAR"](u).index(v)
    for u in WATCHED:
        if u != X:
            stock[ids[u]] = int(u not in (L, RING[0], RING[2]))
        assert not mask[ids[u]]
    for u, bits in ((33358340, 1), (32670723, 2), (BRIGHT, 4)):
        mask[ids[u]] = bits
    start = LAB["SP"]["Settlement"](
        replace(mount, hand=hand, stock=stock, mask=mask)
    ).advance()
    original = LAB["reserve"](start, [ids[u] for u in starts])
    LAB["admit"](original, [ids[u] for u in starts])
    assert original.settled and LAB["book"](original) == LAB["book"](authentic)

    def mark(b):
        return {
            u: [
                int(b.credit[ids[u]]),
                int(b.debit[ids[u]]),
                int(b.mask[ids[u]]),
                W["page"](b, ids, addr, u),
            ]
            for u in WATCHED
        }

    def cut(b, begin):
        finish = mark(b)
        words = {}
        for u, (c, d, m, p) in begin.items():
            body = b.words(ids[u])[c + d :].tobytes()
            if body:
                words[u] = body.hex()
            else:
                assert finish[u] == [c, d, m, p]
        n = sum(len(s) // 2 for s in words.values())
        assert n == sum(v[0] + v[1] for v in finish.values()) - sum(
            v[0] + v[1] for v in begin.values()
        )
        return dict(words=words, changed={u: finish[u] for u in words})

    def enter(b, u):
        LAB["admit"](b, [ids[u]], limit=0)

    def price(b, u):
        sibling = LAB["reserve"](b, [ids[u], ids[u]])
        for cost in range(3):
            if LAB["ATTEMPT"](sibling, ids[u]):
                sent = int(sibling.words(ids[u])[-1])
                v = W["NEAR"](u)[sent % 8]
                return [
                    cost,
                    sent,
                    v,
                    int(sibling.words(ids[v])[-1]),
                    int(sibling.credit[ids[v]]),
                ]
            if cost < 2:
                enter(sibling, u)
        raise AssertionError("Two extra grants cannot fail on an ordinary working door")

    def gated(b, path):
        for u, v in zip(path, path[1:]):
            assert LAB["ATTEMPT"](b, ids[u])
            raw = int(b.words(ids[u])[-1])
            assert raw % 8 < 3 and W["NEAR"](u)[raw % 8] == v

    charged = LAB["reserve"](original, [ids[BRIGHT]])
    enter(charged, BRIGHT)
    gated(charged, PREP)
    totals = int(charged.debit.sum())
    charged.advance()
    assert charged.settled and int(charged.debit.sum()) == totals
    paid_prep = cut(charged, mark(original))
    held = LAB["reserve"](charged, [ids[RUN[0]]])
    enter(held, RUN[0])
    first = RUN.index(RING[1])
    gated(held, RUN[: first + 1])
    opening = cut(held, mark(charged))
    assert W["page"](held, ids, addr, RING[1]) == [RING[1], 1]
    prices_before = {u: price(held, u) for u in (RING[1], RING[2])}
    readings = {}
    for name, rail in SIDES.items():
        b = LAB["reserve"](held, [ids[rail[0]]])
        enter(b, rail[0])
        gated(b, rail)
        assert not b.remaining
        pilot = cut(b, mark(held))
        assert all(not LAB["ATTEMPT"](b, ids[u]) for u in rail)
        prices_after = {u: price(b, u) for u in (RING[1], RING[2])}
        before = mark(b)
        b.advance()
        assert b.settled
        science = cut(b, before)
        assert int(b.debit.sum() - original.debit.sum()) == len(PREP) - 1 + len(
            rail
        ) - 1 + len(RUN) - 1 + int(case == "flight")
        assert b.stock[ids[X]] == 1 and b.stock[ids[L]] == int(case == "flight")
        readings[name] = dict(pilot=pilot, science=science, prices=prices_after)
    roster = {
        u: [W["NEAR"](u), [addr[j] for j in mount.priority[ids[u]] if j >= 0]]
        for u in WATCHED
    }
    return dict(
        roster=roster,
        original=[int(original.credit.sum()), int(original.debit.sum())],
        initial=mark(original),
        prices=prices_before,
        prepare=paid_prep,
        opening=opening,
        settings=readings,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for turn in (-1, 1):
        for case in ("flight", "blank"):
            row = run(3, turn, case)
            assert row == run(4, turn, case)
            data[f"{turn}/{case}"] = row
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Late marker choices on both original optical senses, occupied/vacant X and two collars agree."
    )
