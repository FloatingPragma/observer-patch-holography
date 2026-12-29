"""Calibrate opposite paid impulses at the same retained-source detector."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
CARRIER = HERE.parent / "wake/reporter/prepaid/exterior/stationary/circuit/held/radar/carrier"
RIG = run_path(str(CARRIER / "acquire.py"))
LAB, PAY = RIG["LAB"], RIG["pay"]
TARGET = 20
NEIGHBOURS = (23, 27, 115)


def acquire(width):
    rig = LAB["RIG"]["prepare"](width)
    from continuation import advance_reserved, reserve
    from engine import Settlement

    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    ex = json.loads(gzip.decompress((RIG["EXTERIOR"].parent / "books.json.gz").read_bytes()))
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, n in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + n) % 3
    base = Settlement(replace(base.a, stock=base.stock.copy(), hand=hand,
                              mask=base.mask.copy())).advance()
    roster = {}
    form = LAB["instrument"](rig, roster, set())

    contacts = {}

    def station(h):
        assert mesh.active[loc(h)]
        if str(h) not in contacts:
            contacts[str(h)] = RIG["RADAR"]["ROSTER"](mesh, h)
        return contacts[str(h)]

    seen = {b}
    front = {b}
    for _ in range(4):
        front = {v for h in front for v in station(h)["doors"]} - seen
        seen |= front

    def paid(bank, u):
        ticket = PAY(bank, u)
        if ticket:
            for h in ticket[:2]:
                station(int(h))
        return ticket

    def buy(bank, h):
        """On separate copies, actually make each unsuccessful bid before accepting one."""
        for offer in range(3):
            u = loc(h)
            attempt = reserve(bank, [u] * offer)
            advance_reserved(attempt, [u] * offer, limit=0)
            ticket = paid(attempt, u)
            if ticket is not None:
                assert ticket[1] is not None
                return attempt, [offer, ticket]
        raise AssertionError("Two grants did not buy an ordinary job")

    def cash(bank, h):
        u = loc(h)
        other, first = buy(bank, h)
        jobs = [first[1]]
        while (t := paid(other, u)) is not None:
            jobs.append(t)
        return [first[0], jobs]

    def weights(bank):
        return [buy(bank, h)[1] for h in (b, c)]

    def pulse(bank, h):
        """Give exactly one grant even if an earlier payment made the job cheaper."""
        _, quote = buy(bank, h)
        u = loc(h)
        child = reserve(bank, [u])
        advance_reserved(child, [u], limit=0)
        ticket = paid(child, u)
        assert quote[0] <= 1 and ticket == quote[1]
        return child, [quote[0], ticket]

    def run(opening, where, kick, timing):
        bank = reserve(opening, [])
        guide = None
        if timing == "early":
            bank, guide = pulse(bank, TARGET)
        before = cash(bank, TARGET)
        launch = None
        if where == TARGET:
            bank = reserve(bank, [loc(TARGET)])
            advance_reserved(bank, [loc(TARGET)], limit=0)
        else:
            bank, launch = pulse(bank, where)
        after_launch = cash(bank, TARGET)
        impact = None
        if kick:
            bank, impact = pulse(bank, 115)
        incoming = cash(bank, TARGET)
        caught_before = {str(h): cash(bank, h) for h in NEIGHBOURS}
        outgoing = []
        while (t := paid(bank, loc(TARGET))) is not None:
            outgoing.append(t)
        caught_after = {str(h): cash(bank, h) for h in NEIGHBOURS}
        end = cash(bank, TARGET)
        if timing == "late":
            bank, guide = pulse(bank, TARGET)
        return bank, dict(
            before=before, launch=launch, afterLaunch=after_launch, kick=impact,
            loaded=incoming, issued=outgoing, caughtBefore=caught_before,
            caughtAfter=caught_after, ending=end, source=weights(bank), guide=guide,
        )

    rows = {}
    for name, donor in zip(("B", "C"), ex["donors"], strict=True):
        original, formation = form(base, donor, 3, {})
        assert formation == ex["rows"][str(donor)]["budgets"]["3"]["shots"]["plain"]
        opening = original
        pilots = []
        for h in NEIGHBOURS:
            for _ in range(3):
                then, purchase = buy(opening, h)
                if int(purchase[1][1]) == TARGET:
                    break  # The qualifying job remains unused in the science specimen.
                opening = then
                pilots.append(purchase)
            else:
                raise AssertionError("Failed to commission an incident door")
        initial = weights(opening)
        arms = {}
        for where in (TARGET, 23, 27):
            for kick in (False, True):
                early, early_book = run(opening, where, kick, "early")
                late, late_book = run(opening, where, kick, "late")
                for key in ("stock", "hand", "debit", "credit", "sent"):
                    assert (getattr(early, key) == getattr(late, key)).all()
                arms[f"{where}/{int(kick)}"] = dict(early=early_book, late=late_book)
        rows[name] = dict(pilots=pilots, start=initial, arms=arms)
    return dict(rows=rows, sources=[b, c], contacts=contacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = acquire(14)
    assert data == acquire(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        tmp = dest.with_suffix(".tmp")
        tmp.write_bytes(gzip.compress(raw, mtime=0))
        tmp.replace(dest)
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Twenty-four exposures match on both collars; early and late programmes have equal final holdings and directed counts.")
