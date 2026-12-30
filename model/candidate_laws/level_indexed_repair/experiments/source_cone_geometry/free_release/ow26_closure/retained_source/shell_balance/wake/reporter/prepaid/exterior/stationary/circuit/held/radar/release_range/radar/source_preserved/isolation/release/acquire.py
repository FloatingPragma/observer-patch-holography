"""Release one signed unit from the same calibrated door on two native preparations."""

import gzip
import json
import sys
from dataclasses import replace
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
RADAR = BASE["RADAR"]
WORK = BASE["WORK"]


def capture(width):
    from continuation import advance_reserved, reserve
    from engine import Settlement

    rig = RADAR["LAB"]["RIG"]["prepare"](width)
    mesh, loc = rig["mesh"], rig["loc"]
    a, b, source = rig["homes"]
    context, _ = rig["source_bank"]([a])
    names = [2 * int(home) + i for home in mesh.names for i in (0, 1)]
    c = loc(source)
    x, r, _ = map(int, mesh.near[c])
    z = loc(7)
    to_c = list(mesh.near[r]).index(c)
    s, y = (int(mesh.near[r, (to_c + d) % 3]) for d in (-1, 1))
    buyers = [c, s, r, y]
    assert len(set(buyers)) == 4 and x == loc(2)
    assert all(context.stock[u] == 1 for u in [x, r, s])
    watched = set(buyers) | {
        int(k) for u in buyers for k in mesh.near[u] if k != mesh.sink
    }
    roster = {}

    def register(home):
        if str(home) not in roster:
            roster[str(home)] = BASE["PARENT"]["ROSTER"](mesh, int(home))

    def books(first, last):
        tape = BASE["PARENT"]["PRIORITY"]["FRESH"](first, last, mesh)
        for home in tape:
            register(home)
        return {str(h): v.hex() for h, v in tape.items()}

    def price(bank, u):
        offers = []
        for n in (0, 1, 2):
            copy = reserve(bank, [u] * n)
            advance_reserved(copy, [u] * n, limit=0)
            paid = WORK(copy, u)
            offers.append(books(bank, copy))
            if paid is not None:
                return offers
            assert not offers[-1]
        raise AssertionError("No payable bid")

    def survey(bank):
        def purchase(budget):
            copy = reserve(bank, budget)
            advance_reserved(copy, budget)
            assert copy.settled
            return {
                str(names[u]): copy.words(u)[int(bank.credit[u] + bank.debit[u]) :]
                .tobytes()
                .hex()
                for u in watched
            }

        return {
            "local": {
                str(names[u]): [
                    int(bank.hand[u]),
                    int(bank.credit[u]),
                    int(bank.debit[u]),
                ]
                for u in watched
            },
            "blank": purchase([]),
            "columns": {"96": {str(names[v]): purchase([v] * 96) for v in buyers}},
        }

    def prepared(n, enrolled):
        stock, hand = context.stock.copy(), context.hand.copy()
        stock[c] = n
        hand[c] = 0
        hand[x] = list(mesh.near[x]).index(z)
        hand[r] = to_c
        if enrolled:
            hand[s] = list(mesh.near[s]).index(r)
        mask = np.zeros_like(mesh.mask)
        mask[[c, x, r]] = [1, 4, 2]
        start = Settlement(replace(mesh, stock=stock, hand=hand, mask=mask))
        bank = reserve(start, [c])
        advance_reserved(bank, [c], limit=0)
        while bank.credit[z] == 0:
            assert not bank.settled
            bank.advance(limit=1)
        return bank, books(start, bank)

    def launch(bank, pay=True, mark=True):
        dose = [s] if pay else []
        out = reserve(bank, dose)
        if mark:
            assert not np.any(out.mask & 8)
            out.mask[s] |= 8
        advance_reserved(out, dose, limit=0)
        return out

    def local_bids(bank):
        return {str(names[u]): price(bank, u) for u in (loc(b), c, s, r)}

    def free(bank, with_survey):
        out = launch(bank)
        hearings = []
        panels = []
        bids = []

        def assay():
            bids.append(local_bids(out))
            if with_survey:
                panels.append(survey(out))

        assay()
        positions = 0
        while not out.settled and positions < 2:
            before = reserve(out, [])
            out.advance(limit=1)
            words = books(before, out)
            hearings.append(words)
            tagged = sum(
                (w % 8 < 3) and (w >> 3 & 8 != 0)
                for tape in words.values()
                for w in bytes.fromhex(tape)
            )
            if tagged:
                positions += tagged
                assay()
        return {"halves": hearings, "bids": bids, "surveys": panels}

    def shortened(bank, visits, pay, mark):
        out = launch(bank, pay=pay, mark=mark)
        words = []
        for _ in range(visits):
            first = reserve(out, [])
            out.advance(limit=1)
            words.append(books(first, out))
        return words

    for u in watched | {loc(b), z, x}:
        register(names[u])
    rows = {}
    for n in (1, 2):
        for enrolled in (True, False):
            bank, preparation = prepared(n, enrolled)
            reading = {
                "preparation": preparation,
                "opening": {
                    str(names[u]): [int(bank.credit[u]), int(bank.debit[u])]
                    for u in (c, s, r, y, z)
                },
                "opening_bids": local_bids(bank),
            }
            shot = free(bank, enrolled)
            reading["free"] = shot
            count = len(shot["halves"])
            reading["without_grant"] = shortened(bank, count, False, True)
            reading["without_mark"] = shortened(bank, count, True, False)
            if enrolled:
                fixed = launch(bank)
                reading["selected"] = []
                for h in (s, r):
                    old = reserve(fixed, [])
                    assert WORK(fixed, h) is not None
                    reading["selected"].append(books(old, fixed))
                reading["selected_bids"] = local_bids(fixed)
            key = f"{n}/" + ("enrolled" if enrolled else "bypass")
            rows[key] = reading
    return {
        "homes": {
            k: names[v] for k, v in dict(B=loc(b), C=c, S=s, R=r, Y=y, X=x, Z=z).items()
        },
        "roster": roster,
        "rows": rows,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. Pass --record to create a missing archive."
        )
    data = {str(w): capture(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=9, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "Both bounded Level 202 releases, their bids and all control copies reproduced."
    )
