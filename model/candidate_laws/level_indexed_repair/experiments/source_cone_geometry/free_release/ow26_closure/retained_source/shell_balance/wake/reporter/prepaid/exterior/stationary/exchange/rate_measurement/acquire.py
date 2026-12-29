"""Exchange pulses on the surviving paid source and weigh the two landmarks at the cut."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
EXCHANGE = run_path(str(HERE.parent / "acquire.py"))
WAKE = EXCHANGE["WAKE"]
STATIONS = EXCHANGE["STATIONS"]
RADAR = run_path(str(HERE.parents[1] / "circuit/held/radar/carrier/acquire.py"))
MOUNTS = ((6, 6), (12, 12), (24, 24), (24, 6), (6, 24))


def capture(width, references=False, shell=False):
    rig = WAKE["LAB"]["RIG"]["prepare"](width)
    from continuation import advance_reserved, reserve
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
    opening = json.loads(
        gzip.decompress((EXCHANGE["EXTERIOR"].parent / "books.json.gz").read_bytes())
    )
    carrier = (
        json.loads(gzip.decompress((RADAR["HERE"] / "books.json.gz").read_bytes()))
        if shell
        else None
    )
    stations = (20, 23) if shell else STATIONS
    roster, losses = {}, set()
    shot = WAKE["LAB"]["instrument"](rig, roster, losses)

    def changed(start, stop):
        words = RADAR["RADAR"]["PRIORITY"]["FRESH"](start, stop, mesh)
        for h in words:
            roster[str(h)] = RADAR["RADAR"]["ROSTER"](mesh, int(h))
        return {h: v.hex() for h, v in words.items()}

    def bids(bank):
        out = {}
        for h in (b, c):
            u = loc(h)
            offers = []
            for n in (0, 1, 2):
                cp = reserve(bank, [u] * 2)
                advance_reserved(cp, [u] * n, limit=0)
                ticket = RADAR["pay"](cp, u)
                offers.append(changed(bank, cp))
                if ticket is not None:
                    break
            assert len(offers[-1]) == 2
            out[str(h)] = offers
        return out

    rows = {}
    for arm, donor, count in (
        ("blank", opening["donors"][0], 0),
        ("B", opening["donors"][0], 3),
        ("C", opening["donors"][1], 3),
    ):
        if shell:
            archived = carrier["rows"][arm + "3" if count else "blank"]
            donor = archived["donor"]
            funds = [loc(donor)] * count
            bank = reserve(base, funds)
            bank.mask[loc(donor)] = 1
            for h in (b, c):
                bank.mask[loc(h)] = 2
            for h in carrier["guards"]:
                bank.mask[loc(h)] |= 4
            advance_reserved(bank, funds)
            orig = archived["modes"]["route"]["formation"]
            both = {
                h: orig["cut"].get(h, "") + orig["rest"].get(h, "")
                for h in orig["cut"] | orig["rest"]
            }
            assert changed(base, bank) == both
        else:
            bank, prefix = shot(base, donor, count, {})
            assert (
                prefix
                == opening["rows"][str(donor)]["budgets"][str(count)]["shots"]["plain"]
            )
        vacancies = [h for h in (b, c) if bank.stock[loc(h)] == 0]
        protocols = [(f"{left}+{right}", left, right, ()) for left, right in MOUNTS]
        if references:
            protocols = []
            for a_ref, b_ref in ((115, 10), (127, 102)):
                for a_units, b_units in (
                    (3, 3),
                    (6, 6),
                    (12, 12),
                    (6, 12),
                    (12, 6),
                    (24, 24),
                ):
                    name = f"{a_ref}+{b_ref}/{a_units}+{b_units}"
                    protocols.append(
                        (name, 24, 6, (a_ref,) * a_units + (b_ref,) * b_units)
                    )
        for name, left, right, refs in protocols:
            funds = [loc(stations[0])] * left + [loc(stations[1])] * right
            funds.extend(loc(h) for h in refs)
            run = reserve(bank, funds)
            advance_reserved(run, funds, limit=0)
            safe = 0
            until = None
            while not run.settled:
                run.advance(limit=1)
                if any(run.credit[loc(h)] != bank.credit[loc(h)] for h in vacancies):
                    until = changed(bank, run)
                    break
                safe += 1
            cut = reserve(bank, funds)
            advance_reserved(cut, funds, limit=safe)
            assert all(cut.credit[loc(h)] == bank.credit[loc(h)] for h in vacancies)
            rows[f"{arm}/{name}"] = {
                "before": bids(bank),
                "after": bids(cut),
                "start": [int(bank.credit[loc(h)]) for h in stations],
                "words": changed(bank, cut),
                "firstFill": until,
            }
    assert not losses
    return {"roster": roster, "sources": [b, c], "rows": rows}


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or args not in (
        [],
        ["--record"],
        ["--references"],
        ["--references", "--record"],
        ["--shell"],
        ["--shell", "--record"],
    ):
        raise SystemExit(
            "Use assertions. Choose --references for extra payers or --shell for 20/23."
        )
    references = "--references" in args
    shell = "--shell" in args
    data = capture(14, references, shell)
    assert data == capture(18, references, shell)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / (
        "shell.json.gz"
        if shell
        else "references.json.gz"
        if references
        else "books.json.gz"
    )
    if "--record" in args:
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(f"Reproduced {len(data['rows'])} exposures on each of two collars.")
