"""Challenge the captured unit at 124 on the archived occupied/vacant flight."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[2]
RANGE = EXPERIMENTS / (
    "source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/"
    "wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range"
)
OLD = run_path(str(RANGE / "acquire.py"))
PAY = run_path(str(RANGE.parent / "carrier/acquire.py"))["pay"]


def read_book(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire(width):
    rig = OLD["LAB"]["RIG"]["prepare"](width)
    from engine import Settlement
    from continuation import reserve, advance_reserved

    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, n in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + n) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    series = read_book(RANGE / "books.json.gz")["rows"]
    carrier = OLD["CARRIER"]
    donor = carrier["rows"]["C3"]["donor"]
    charts = {}

    def tape(prior, bank):
        entries = OLD["RADAR"]["PRIORITY"]["FRESH"](prior, bank, mesh)
        for name in entries:
            charts[str(name)] = OLD["RADAR"]["ROSTER"](mesh, int(name))
        return {str(h): v.hex() for h, v in entries.items()}

    def give(parent, site, n, limit=-1):
        grant = [loc(site)] * n
        cp = reserve(parent, grant)
        advance_reserved(cp, grant, limit=limit)
        return cp

    def bid(parent, site):
        attempts = []
        for amount in range(3):
            cp = give(parent, site, amount, limit=0)
            ticket = PAY(cp, loc(site))
            results = tape(parent, cp)
            attempts.append(results)
            if ticket is not None:
                return attempts
            assert not results
        raise AssertionError(site)

    def exposure(arm, funding, ink):
        site, n = funding
        grants = [loc(site)] * n
        bank = reserve(base, grants)
        if ink:
            bank.mask[loc(site)] = 1
            for h in (b, c):
                bank.mask[loc(h)] = 2
            for h in carrier["guards"]:
                bank.mask[loc(h)] |= 4
        advance_reserved(bank, grants)
        formation = tape(base, bank)
        if ink:
            previous = carrier["rows"][arm]["modes"]["route"]["formation"]
            assert formation == {
                h: previous["cut"].get(h, "") + previous["rest"].get(h, "")
                for h in previous["cut"].keys() | previous["rest"].keys()
            }
        opening = bank
        science = [loc(20)]
        bank = reserve(opening, science)
        if ink:
            bank.mask[loc(20)] |= 16
        advance_reserved(bank, science, limit=0)
        cuts = []
        prior = opening
        for k in range(3):
            if k:
                count = int(bank.debit.sum())
                while int(bank.debit.sum()) == count:
                    assert not bank.settled
                    bank.advance(limit=1)
            leg = tape(prior, bank)
            if ink:
                assert leg == series[f"{arm}/0/20"][k]["leg"]
            cuts.append(
                {
                    "leg": leg,
                    "bids": {str(h): bid(bank, h) for h in (20, 115, 124, b, c)},
                }
            )
            prior = reserve(bank, [])
        bank.advance()
        assert bank.settled and not tape(prior, bank)
        shots = []
        for k in range(1, 36):
            current = bank
            bank = give(current, 124, 1)
            assert bank.settled and bank.stock[mesh.sink] == current.stock[mesh.sink]
            record = dict(
                words=tape(current, bank), credit124=int(bank.credit[loc(124)])
            )
            if k in (11, 14, 35):
                record["source_before"] = bid(current, c)
                record["source_after"] = bid(bank, c)
            if k == 11 and arm in ("blank", "localC"):
                probe = give(current, 124, 1, limit=0)
                original = int(probe.debit.sum())
                hit = []
                for paid in range(11 if arm == "localC" else 10):
                    while int(probe.debit.sum()) < original + paid:
                        assert not probe.settled
                        probe.advance(limit=1)
                    if paid >= 8:
                        hit.append(
                            dict(
                                paid=paid,
                                price=bid(probe, c),
                                credit=int(probe.credit[loc(c)]),
                                words=tape(current, probe),
                            )
                        )
                record["impact"] = hit
            shots.append(record)
        return dict(formation=formation, cuts=cuts, shots=shots)

    arms = {
        "blank": (carrier["rows"]["blank"]["donor"], 0),
        "C3": (donor, 3),
        "C1": (donor, 1),
        "localC": (c, 1),
        "localB": (b, 1),
    }
    rows = {name: exposure(name, arm, False) for name, arm in arms.items()}
    marked = {name: exposure(name, arms[name], True) for name in ("blank", "C3")}
    return dict(B=b, C=c, chart=charts, rows=rows, marked=marked)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(14)
    assert data == acquire(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    output = HERE / "books.json.gz"
    if sys.argv[1:] and not output.exists():
        with output.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(output.read_bytes()) == raw
    print(
        "Both original prepared flights and 245 one-grant follow-ups match on two collars."
    )
