"""An autonomous source circuit, its first return, and subsequent unsteered probe flights."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
BASE = PARENT["BASE"]
LAB = PARENT["LAB"]
load = PARENT["load"]
RING = (788060, 788051, 788054, 788053, 788058, 788063, 788060)


def capture(width, held, matched=False, prepared=None):
    from continuation import reserve, advance_reserved

    archive = load(HERE.parents[1] / "books.json.gz")[str(width)]
    phase = load(HERE.parents[3] / "source_ray/transparent.json.gz")[str(width)]
    c = archive["sources"][1]
    roster = archive["roster"]

    def named(short):
        (h,) = [int(h) for h in roster if int(h) % 10**6 == short]
        return h

    ring = [c, *map(named, RING), c]
    modes = iter(("C3", "blank", "direct"))

    def setup(opening, pairs, loc, register, words, clock, bids):
        if next(modes) != "C3":
            return {}
        sites = [
            loc(int(h))
            for h, r in phase["trials"]["C3"]["continuation"]["loading_offers"].items()
            if len(r) == 2
        ]
        assert len(sites) == 20
        bank = reserve(opening, sites)
        advance_reserved(bank, sites)
        assert bank.settled and not words(opening, bank)
        # Holds capacity for the collection programme without admitting this voucher.
        base = reserve(bank, [loc(c)])

        def offers(bank, h):
            for n in (1, 2):
                funds = [loc(h)] * n
                copy = reserve(bank, funds)
                advance_reserved(copy, funds, limit=0)
                paid = LAB["OLD"]["WORK"](copy, loc(h))
                if paid:
                    door = register(h)["doors"][paid[2] % 8]
                    return n, door, words(bank, copy)
                assert not words(bank, copy)
            raise AssertionError("station has no payable working door")

        def remove(bank, h):
            assert bank.stock[loc(h)] >= 1
            bank.stock[loc(h)] -= 1
            bank.stock[bank.a.sink] += 1

        output = {}
        for mode in ("ring", "bypass"):
            start = base
            guide = []
            wanted = {u: v for u, v in zip(ring[1:-2], ring[2:-1], strict=True)}
            wanted[ring[1]] = ring[2] if mode == "ring" else c
            assert len(wanted) == 6
            for h, dest in wanted.items():
                steps = []
                n, _, _ = offers(start, h)
                quiet = n == 2
                if quiet:
                    nxt = reserve(start, [loc(h)])
                    advance_reserved(nxt, [loc(h)])
                    assert nxt.settled and not words(start, nxt)
                    start = nxt
                for _ in range(3):
                    n, address, quote = offers(start, h)
                    assert n == 1
                    if address == dest:
                        break
                    nxt = reserve(start, [loc(h)])
                    advance_reserved(nxt, [loc(h)], limit=0)
                    paid = LAB["OLD"]["WORK"](nxt, loc(h))
                    assert paid and quote == words(start, nxt)
                    remove(nxt, address)
                    nxt.advance()
                    assert nxt.settled
                    steps.append({"catch": address, "words": words(start, nxt)})
                    start = nxt
                assert offers(start, h)[:2] == (1, dest)
                guide.append(
                    {
                        "site": h,
                        "quiet": int(quiet),
                        "jobs": steps,
                        "bid": offers(start, h),
                    }
                )
            ready = {str(h): offers(start, h) for h in [c, *wanted]}
            assert all(ready[str(h)][:2] == (1, dest) for h, dest in wanted.items())
            assert ready[str(c)][:2] == (1, ring[1])
            if prepared is not None:
                output[mode] = prepared(start, ring, loc, register, words, clock, bids)
                continue
            trial = output[mode] = {"guide": guide, "ready": ready, "sources": {}}
            for resident in (False, True):
                original = reserve(start, [])
                if not resident:
                    remove(original, c)
                before = bids(original)
                assert [len(t) - 1 for t in before] == [2, 2 - resident]
                record = trial["sources"][str(int(resident))] = {
                    "before": before,
                    "exposures": {},
                }
                for setting in ("source mark", "unmarked", "withheld"):
                    driven = setting != "withheld"
                    funds = [loc(c)] if driven else []
                    fire = reserve(original, funds)
                    if setting == "source mark":
                        assert not (fire.mask & 8).any()
                        fire.mask[loc(c)] |= 8
                    advance_reserved(fire, funds, limit=0)
                    while (
                        not fire.settled and clock(fire, c)[0] == clock(original, c)[0]
                    ):
                        fire.advance(limit=1)
                    pulse = words(original, fire)
                    returned = clock(fire, c)[0] > clock(original, c)[0]
                    # Exactly the same spent drive unit is retired at C whether
                    # it was absorbed there or an identified return has arrived.
                    if driven:
                        remove(fire, c)
                    fire.advance()
                    assert fire.settled and pulse == words(original, fire)
                    launch = bids(fire)
                    assert [len(t) - 1 for t in launch] == [2, 2 - resident]
                    case = record["exposures"][setting] = {
                        "source_word": pulse,
                        "return": returned,
                        "launch_bids": launch,
                        "source_clock": [clock(original, c), clock(fire, c)],
                        "beams": {},
                    }
                    for key, ref in archive["trials"]["C3"]["continuation"].items():
                        h = int(key)
                        old = BASE["RAY"]["path"](h, ref["cut"], roster)
                        p, y, f = old[-3:]
                        sci = reserve(fire, [loc(h)])
                        advance_reserved(sci, [loc(h)], limit=0)
                        while not sci.settled and clock(sci, y)[1] == clock(fire, y)[1]:
                            sci.advance(limit=1)
                        row = case["beams"][key] = {
                            "words": words(fire, sci),
                            "fork_bid": offers(fire, y),
                            "closing_bids": bids(sci),
                            "fork_clock": [clock(fire, y), clock(sci, y)],
                        }
                        if setting != "source mark" or h == 8:
                            continue
                        landmarks = (c, p, y, f)
                        watched = set(landmarks).union(
                            *(register(j)["doors"] for j in landmarks)
                        )
                        local = {
                            str(j): [int(sci.hand[loc(j)]), *clock(sci, j)]
                            for j in watched
                        }

                        def buy(buyer, n):
                            pool = [loc(buyer)] * n if n else []
                            if matched:
                                pool.extend(
                                    loc(int(k))
                                    for k in archive["trials"]["C3"]["continuation"]
                                    if int(k) != h
                                )
                                if not resident:
                                    pool.append(loc(c))
                            end = reserve(sci, pool)
                            advance_reserved(end, pool)
                            assert end.settled and end.remaining == {loc(c): 1}
                            return words(sci, end)

                        n = 192 if held else 96
                        row["survey"] = {
                            "members": landmarks,
                            "local": local,
                            "zero": buy(c, 0),
                            "columns": {str(j): buy(j, n) for j in landmarks},
                        }
        return output

    box = LAB["mount"](width, continuation=setup, pending_at_20=False)
    return {
        "ring": ring,
        "roster": box["roster"],
        "trials": box["trials"]["C3"]["continuation"],
    }


if __name__ == "__main__":
    flags = set(sys.argv[1:])
    if not __debug__ or not flags <= {"--record", "--held", "--matched"}:
        raise SystemExit("Use assertions. --record creates a missing archive.")
    held = "--held" in flags
    matched = "--matched" in flags
    data = {str(w): capture(w, held, matched) for w in (14, 18)}
    if matched:
        before = load(HERE / ("held.json.gz" if held else "books.json.gz"))
        thin = {}
        for w, box in data.items():
            group = thin[w] = {"roster": box["roster"], "readings": {}}
            for mode, t in box["trials"].items():
                for occ, source in t["sources"].items():
                    for h, beam in source["exposures"]["source mark"]["beams"].items():
                        if "survey" in beam:
                            group["readings"][f"{mode}/{occ}/{h}"] = beam.pop("survey")
                            beam["survey"] = before[w]["trials"][mode]["sources"][occ][
                                "exposures"
                            ]["source mark"]["beams"][h]["survey"]
            assert json.loads(json.dumps(box["trials"])) == before[w]["trials"]
        data = thin
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / (
        ("matched192.json.gz" if held else "matched96.json.gz")
        if matched
        else ("held.json.gz" if held else "books.json.gz")
    )
    if "--record" in flags:
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "All source exposures, later free releases and bilateral work purchases reproduced."
    )
