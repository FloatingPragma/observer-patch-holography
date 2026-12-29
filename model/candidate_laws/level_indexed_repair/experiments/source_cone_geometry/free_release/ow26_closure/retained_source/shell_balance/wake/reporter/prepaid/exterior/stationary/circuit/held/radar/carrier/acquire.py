"""Follow one payable job and one source-authored page across the two radar stations."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE.parent / "acquire.py"))
LAB = RADAR["LAB"]
EXTERIOR = RADAR["EXTERIOR"]
LAW = next(p for p in HERE.parents if (p / "SPEC.md").is_file())
pay = run_path(
    str(
        LAW
        / "experiments/particle_identification/propagation/ordinary_front/work/acquire.py"
    )
)["pay"]


def acquire(width):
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
    original = json.loads(
        gzip.decompress((EXTERIOR.parent / "books.json.gz").read_bytes())
    )
    reporter = original["witnesses"][1]
    (witness_c,) = (int(h) for h in original["roster"] if str(h).endswith("788051"))
    guard_sites = (2, witness_c)
    stations = (20, 23, 16, b, c, 124, reporter)
    chart = {}

    def address(site):
        return 2 * mesh.names[site // 2] + site % 2

    def tape(first, last):
        words = RADAR["PRIORITY"]["FRESH"](first, last, mesh)
        for h in words:
            chart[h] = RADAR["ROSTER"](mesh, int(h))
        return {h: v.hex() for h, v in words.items()}

    def book(bank):
        result = {}
        for h in stations:
            u = loc(h)
            encoded = int(bank.page[u, 0])
            stamp, site = divmod(encoded, 1 << 32)
            result[h] = [
                int(bank.credit[u]),
                [address(site - 1), stamp] if encoded else None,
            ]
        return result

    def price(bank, h):
        u = loc(h)
        chart[str(h)] = RADAR["ROSTER"](mesh, h)
        offers = []
        for amount in range(3):
            fork = reserve(bank, [u] * 2)
            advance_reserved(fork, [u] * amount, limit=0)
            ticket = pay(fork, u)
            signed = tape(bank, fork)
            offers.append(signed)
            if ticket is not None:
                assert len(signed) == 2
                return offers
            assert not signed
        raise AssertionError("Missing payable outlet")

    def source(donor, n, mode):
        funds = [loc(donor)] * n
        bank = reserve(base, funds)
        labelled = mode != "plain"
        if labelled:
            bank.mask[loc(donor)] = 1
            for h in (b, c):
                bank.mask[loc(h)] = 6 if mode == "early" else 2
            if mode == "route":
                for h in guard_sites:
                    bank.mask[loc(h)] |= 4
        advance_reserved(bank, funds, limit=0)
        cut = base
        author = None
        while True:
            if author is None and n:
                touched = [
                    h for h in (b, c) if bank.credit[loc(h)] > base.credit[loc(h)]
                ]
                if touched:
                    (author,) = touched
                    cut = reserve(bank, [])
                    if mode == "sealed":
                        assert book(bank)[author] == [1, [author, 1]]
                        bank.mask[loc(author)] |= 4
            if bank.settled:
                break
            bank.advance(limit=1)
        assert (
            bool(n) == bool(author) and bank.stock[mesh.sink] == base.stock[mesh.sink]
        )
        return bank, dict(
            cut=tape(base, cut), rest=tape(cut, bank), author=author, book=book(bank)
        )

    def release(opening, site, mode):
        u = loc(site)
        bank = reserve(opening, [u])
        if mode != "plain":
            bank.mask[u] |= 16
        advance_reserved(bank, [u], limit=0)
        cuts = []
        old_total = int(opening.debit.sum())
        while True:
            paid = int(bank.debit.sum()) - old_total
            if paid == len(cuts) and paid <= 2:
                quotes = {h: price(bank, h) for h in (20, 23, b, c)}
                cuts.append(dict(book=book(bank), prices=quotes))
            if bank.settled:
                break
            bank.advance(limit=1)
        assert len(cuts) == 3 and bank.stock[mesh.sink] == opening.stock[mesh.sink]
        return dict(cuts=cuts, words=tape(opening, bank), after=book(bank))

    rows = {}
    for name, donor, n in [
        ("B3", original["donors"][0], 3),
        ("C3", original["donors"][1], 3),
        ("B2", original["donors"][0], 2),
        ("blank", original["donors"][0], 0),
    ]:
        modes = {}
        for mode in ("route", "sealed", "early", "unsealed", "plain"):
            opening, record = source(donor, n, mode)
            if mode == "plain":
                joined = {
                    h: record["cut"].get(h, "") + record["rest"].get(h, "")
                    for h in record["cut"].keys() | record["rest"].keys()
                }
                assert (
                    joined
                    == original["rows"][str(donor)]["budgets"][str(n)]["shots"][
                        "plain"
                    ]["words"]
                )
            arms = {site: release(opening, site, mode) for site in (20, 23)}
            modes[mode] = dict(formation=record, arms=arms)
            if name == "B3" and mode in ("route", "plain"):
                guides = {}
                for guide in (23, 115):
                    funds = [loc(guide)]
                    guided = reserve(opening, funds)
                    advance_reserved(guided, funds)
                    assert guided.settled
                    cases = {site: release(guided, site, mode) for site in (20, 23)}
                    guides[guide] = dict(
                        words=tape(opening, guided), book=book(guided), arms=cases
                    )
                modes[mode]["guides"] = guides
        rows[name] = dict(donor=donor, modes=modes)
    return dict(
        rows=rows, stations=stations, sources=[b, c], guards=guard_sites, roster=chart
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--record", action="store_true")
    opts = p.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = acquire(14)
    assert data == acquire(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    fn = HERE / "books.json.gz"
    if opts.record:
        temp = fn.with_suffix(".tmp")
        temp.write_bytes(gzip.compress(raw, mtime=0))
        temp.replace(fn)
    assert gzip.decompress(fn.read_bytes()) == raw
    print(
        "Two launch stations, four preparations and five label settings reproduce on both collars."
    )
