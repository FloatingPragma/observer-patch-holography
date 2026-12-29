"""Price both conserved deposit readouts on the original all-open reunion."""

import argparse
from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RELEASE = runpy.run_path(str(HERE.parent / "release/acquire.py"))
LAB, JUNCTION, PATHS = (RELEASE[k] for k in ("LAB", "JUNCTION", "PATHS"))
SITES = range(38)


def assay(bank):
    prices = []
    for u in SITES:
        cp = LAB["reserve"](bank, {u: 2})
        start = cp.credit + cp.debit
        free = 0
        while (status := LAB["mounted"](cp, u)) == 0:
            free += 1
        assert status == 8
        for cost in (1, 2):
            LAB["admit"](cp, {u: 1}, limit=0)
            status = LAB["mounted"](cp, u)
            if status == 0:
                break
            assert status == 8
        assert status == 0
        prices.append([free, cost, LAB["records"](cp, start)])
    return prices


def prepare(reverse, primer=False):
    g = LAB["prepare"](0, placement=1, seed=1879, stock=1, reverse_priority=reverse)
    doors = LAB["station_map"](g)
    h = g.hand.copy()
    for path in PATHS:
        h[path[1]] = doors[path[1]].index(5)
        for u, v in zip(path[2:], path[3:]):
            h[u] = doors[u].index(v)
    stock = g.stock.copy()
    if primer:
        stock[8] = 0
        h[5] = doors[5].index(8)
    base = LAB["Settlement"](replace(g, hand=h, stock=stock, mask=g.mask * 0))
    base.advance()
    assert base.settled and not (base.credit + base.debit).any()
    return base


def run(reverse):
    base = prepare(reverse)
    triples = {}
    for i in range(4):
        for j in range(4 - i):
            k = 3 - i - j
            bank = JUNCTION["funded"](base, {0: i, 16: j, 8: k})
            triples[f"{i}{j}{k}"] = assay(bank)
    cases = {}
    for name, donors in (
        ("sham", []),
        ("0", [0]),
        ("16", [16]),
        ("8", [8]),
        ("three", [0, 16, 8]),
    ):
        bank = JUNCTION["funded"](base, Counter(donors))
        before = assay(bank)
        cut = bank.credit + bank.debit
        for donor in donors:
            LAB["pay"](bank, donor)
        incoming = LAB["records"](bank, cut)
        capture = assay(bank)
        selections = {}
        for source, extra in (("load", {5: 2}), ("park", {4: 2}), ("off", {})):
            cp = JUNCTION["funded"](bank, extra)
            loaded = assay(cp)
            start = cp.credit + cp.debit
            count = 0
            while (status := LAB["mounted"](cp, 5)) == 0:
                count += 1
            assert status == 8
            selections[source] = dict(
                loaded=loaded,
                out=LAB["records"](cp, start),
                paid=count,
                stop=status,
                final=assay(cp),
            )
        cp = LAB["reserve"](bank, {})
        start = cp.credit + cp.debit
        while not cp.settled and cp.credit[4] == 0:
            cp.advance(limit=1, reverse=reverse)
        flight = LAB["records"](cp, start)
        at4 = assay(cp)
        start = cp.credit + cp.debit
        cp.advance(reverse=reverse)
        assert cp.settled
        after = LAB["records"](cp, start)
        cases[name] = dict(
            before=before,
            incoming=incoming,
            capture=capture,
            selections=selections,
            flight=flight,
            at4=at4,
            after=after,
            final=assay(cp),
        )
    precursor = prepare(reverse, True)
    prepared = JUNCTION["funded"](precursor, {0: 1})
    start = prepared.credit + prepared.debit
    LAB["pay"](prepared, 0)
    LAB["pay"](prepared, 5)
    prepared.advance()
    assert prepared.settled
    pilot = LAB["records"](prepared, start)
    matched = {}
    for donor in (16, 8):
        cp = JUNCTION["funded"](prepared, {donor: 1})
        start = cp.credit + cp.debit
        LAB["pay"](cp, donor)
        capture = LAB["records"](cp, start)
        at5 = assay(cp)
        start = cp.credit + cp.debit
        while not cp.settled and cp.credit[4] == 0:
            cp.advance(limit=1, reverse=reverse)
        flight = LAB["records"](cp, start)
        matched[str(donor)] = dict(
            capture=capture, at5=at5, flight=flight, at4=assay(cp)
        )
    return dict(
        opening=assay(base),
        triples=triples,
        cases=cases,
        primed=dict(
            before=assay(precursor), pilot=pilot, opening=assay(prepared), cases=matched
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--record", action="store_true")
    if not __debug__:
        p.error("Enable assertions")
    data = {mode: run(mode == "reversed") for mode in ("ordinary", "reversed")}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if p.parse_args().record:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Reproduced both free-release openings, source calibrations and all local price tests."
    )
