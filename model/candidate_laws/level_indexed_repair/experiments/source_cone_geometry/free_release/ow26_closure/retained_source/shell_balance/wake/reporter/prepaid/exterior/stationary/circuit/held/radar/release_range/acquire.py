"""Range the released job to the two measured source landmarks on copies of each cut."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE.parent / "acquire.py"))
LAB = RADAR["LAB"]
CARRIER = json.loads(
    gzip.decompress((HERE.parent / "carrier/books.json.gz").read_bytes())
)


def capture(width):
    rig = LAB["RIG"]["prepare"](width)
    from continuation import reserve, advance_reserved
    from engine import Settlement

    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, n in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + n) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    names = [2 * name + j for name in mesh.names for j in (0, 1)]
    members = sorted({20, 23, 16, 18, 115, 124, 27, 29, 30, b, c})
    neighbours = {int(v) for h in members for v in mesh.near[loc(h)] if v != mesh.sink}
    watched = sorted(set(members) | {names[j] for j in neighbours})
    chart = {h: RADAR["ROSTER"](mesh, h) for h in watched}

    def pay(bank, h, count, *, limit=-1):
        budget = [] if count == 0 else [loc(h)] * count
        child = reserve(bank, budget)
        advance_reserved(child, budget, limit=limit)
        return child

    def compact(start, end):
        return {
            h: w.hex() for h, w in RADAR["PRIORITY"]["FRESH"](start, end, mesh).items()
        }

    def dated(bank):
        return {
            h: [
                int(bank.hand[loc(h)]),
                int(bank.credit[loc(h)]),
                int(bank.debit[loc(h)]),
            ]
            for h in watched
        }

    def column(cut, end):
        return {
            h: end.words(loc(h))[cut.credit[loc(h)] + cut.debit[loc(h)] :]
            .tobytes()
            .hex()
            for h in watched
        }

    def enroll(cut):
        quiet = pay(cut, None, 0)
        surveys = {}
        for dose in (24, 96):
            purchases = {}
            for h in members:
                trial = pay(cut, h, dose)
                assert trial.settled
                purchases[h] = column(cut, trial)
            surveys[dose] = purchases
        return {"local": dated(cut), "blank": column(cut, quiet), "columns": surveys}

    output = {}
    for arm in ("B3", "C3", "blank", "B2"):
        previous = CARRIER["rows"][arm]
        donor = previous["donor"]
        paid = {"B3": 3, "C3": 3, "B2": 2, "blank": 0}[arm]
        budget = [loc(donor)] * paid
        opening = reserve(base, budget)
        opening.mask[loc(donor)] = 1
        for h in (b, c):
            opening.mask[loc(h)] = 2
        for h in CARRIER["guards"]:
            opening.mask[loc(h)] |= 4
        advance_reserved(opening, budget)
        old = previous["modes"]["route"]
        merged = {
            h: old["formation"]["cut"].get(h, "") + old["formation"]["rest"].get(h, "")
            for h in old["formation"]["cut"].keys() | old["formation"]["rest"].keys()
        }
        assert compact(base, opening) == merged
        for guide in [None, 23, 115] if arm == "B3" else [None]:
            prepared = opening if guide is None else pay(opening, guide, 1)
            oldrow = old if guide is None else old["guides"][str(guide)]
            if guide is not None:
                assert compact(opening, prepared) == oldrow["words"]
            for caller in (20, 23):
                funds = [loc(caller)]
                mobile = reserve(prepared, funds)
                mobile.mask[loc(caller)] |= 16
                advance_reserved(mobile, funds, limit=0)
                count = int(mobile.debit.sum())
                last = prepared
                records = []
                for i in range(3):
                    assert int(mobile.debit.sum()) == count + i
                    records.append(
                        {"leg": compact(last, mobile), "survey": enroll(mobile)}
                    )
                    last = reserve(mobile, [])
                    if i < 2:
                        while int(mobile.debit.sum()) == count + i:
                            assert not mobile.settled
                            mobile.advance(limit=1)
                mobile.advance()
                assert compact(prepared, mobile) == oldrow["arms"][str(caller)]["words"]
                output[f"{arm}/{guide or 0}/{caller}"] = records
    return {"sources": [b, c], "members": members, "roster": chart, "rows": output}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = capture(14)
    assert data == capture(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as store:
            store.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Reproduced both doses at all three cuts on both collars.")
