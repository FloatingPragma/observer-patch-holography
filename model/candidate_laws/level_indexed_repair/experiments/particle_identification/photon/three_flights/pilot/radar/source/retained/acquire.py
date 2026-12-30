"""Measure an off-path deposit before and after a timed pulse through its former guide."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
physics, lab, design = P["physics"], P["LAB"], P["design"]
reserve, advance = P["reserve"], P["advance_reserved"]
SOURCE, TURN, CALLER, PILOT = 1603, 1940, 160, 167


def assay(bank, loc, home=SOURCE):
    """Price one source issue on a copy with other spending paused."""
    index = loc[home]
    result = []
    for n in (0, 1, 2):
        # Keep one optional additional bid in reserve throughout the test.
        copy = reserve(bank, {index: n + 1})
        advance(copy, {index: n} if n else {}, limit=0)
        before = P["pages"](copy, loc)
        debit = copy.debit[index]
        view = lab["View"](*(getattr(copy, k).ctypes.data for k in lab["FIELDS"]))
        while not copy.settled:
            limits = np.ones_like(copy.stock)
            limits[index] += int(copy.debit[index] == debit)
            held = np.maximum(copy.stock - limits, 0)
            copy.stock -= held
            try:
                err = lab["native"]().advance(
                    ctypes.byref(view),
                    copy.a.sink,
                    copy.a.bea,
                    copy.front.shape[1],
                    False,
                    1,
                )
            finally:
                copy.stock += held
            assert not err
        after = P["pages"](copy, loc)
        result.append(
            {
                h: words[len(before.get(h, "")) :]
                for h, words in after.items()
                if words != before.get(h, "")
            }
        )
        assert copy.stock.sum() == bank.stock.sum() + n
    return result


def prepare(mesh, loc, science, formation):
    ref, _, closing = design["find"]()
    hand = np.zeros_like(mesh.hand)
    stock = np.zeros_like(mesh.stock)
    for path in (ref, science, closing[::-1]):
        for u, v in zip(path[1:-1], path[2:]):
            assert not stock[loc[u]]
            stock[loc[u]] = 1
            hand[loc[u]] = physics["chart"](u).index(v)
    for u, v in ((TURN, 2035), (CALLER, PILOT), (PILOT, 164), (164, SOURCE)):
        stock[loc[u]] = 1
        hand[loc[u]] = physics["chart"](u).index(v)
    if formation == "diverted":
        stock[loc[189]] = 0
        hand[loc[164]] = physics["chart"](164).index(189)
    assert not stock[loc[SOURCE]]
    order = np.sort(np.where(mesh.near == mesh.sink, -1, mesh.near), axis=1)
    order[loc[CALLER]] = [loc[u] for u in (417, 1601, PILOT)]
    bank = physics["Settlement"](
        replace(
            mesh, stock=stock, hand=hand, priority=order, mask=np.zeros_like(mesh.mask)
        )
    ).advance()
    grant = (
        {}
        if formation == "vacant"
        else {loc[SOURCE if formation == "direct" else TURN]: 1}
    )
    bank = reserve(bank, grant)
    advance(bank, grant)
    expected = stock.copy()
    expected[loc[SOURCE]] = int(formation in ("direct", "routed"))
    if formation == "diverted":
        expected[loc[189]] = 1
    assert np.array_equal(bank.stock, expected)
    return bank


def run(
    mesh,
    loc,
    science,
    formation,
    launch,
    muted,
    intercept=False,
    survey=False,
    free=False,
):
    bank = prepare(mesh, loc, science, formation)
    expected, order = bank.stock, bank.a.priority
    prefix = P["pages"](bank, loc)
    if free:
        result = {"formation": prefix}
        for units in (0, 1):
            stimulus = {loc[1947]: units}
            child = reserve(bank, stimulus)
            advance(child, stimulus)
            result[str(units)] = P["pages"](child, loc)
        return result
    if survey:
        return {"formation": prefix, "bid": assay(bank, loc, TURN)}
    bids = [assay(bank, loc)]
    # Grant the same measuring work after each formation and retain the
    # local journal prefixes; the pulse source mark cannot drive a payment.
    funds = {loc[PILOT]: 192, loc[CALLER]: 1}
    bank = reserve(bank, funds)
    advance(bank, funds, limit=0)
    bank.mask[loc[CALLER]] = 1
    homes = (CALLER, 162, 164, 417, 1601)
    protected = np.array([loc[h] for h in homes] + ([loc[TURN]] if intercept else []))
    old_words = {h: int(bank.debit[loc[h]] + bank.credit[loc[h]]) for h in homes}
    old_debit = bank.debit.copy()
    intake = {}
    for h, v in ((417, 320), (1601, 1606)):
        intake[h] = 3 + list(order[loc[h]]).index(loc[v])
    view = lab["View"](*(getattr(bank, k).ctypes.data for k in lab["FIELDS"]))
    while not bank.settled:
        pilot = sum(w % 8 == 5 for w in bank.words(loc[CALLER])[old_words[CALLER] :])
        fired = bank.debit - old_debit
        terminal = []
        for h in (417, 1601):
            tape = bank.words(loc[h])[old_words[h] :]
            ready = any(w == 8 + intake[h] for w in tape)
            terminal.append(1 + int(ready and not fired[loc[h]]))
        limits = np.array(
            [
                1 + 3 * int(pilot >= launch and not muted and not fired[loc[CALLER]]),
                1 + int(bank.mask[loc[162]] and not fired[loc[162]]),
                1,
                *terminal,
                *([1] if intercept else []),
            ]
        )
        held = np.maximum(bank.stock[protected] - limits, 0)
        bank.stock[protected] -= held
        try:
            err = lab["native"]().advance(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                False,
                1,
            )
        finally:
            bank.stock[protected] += held
        assert not err
    assert bank.stock.sum() == int(expected.sum()) + 193 and bank.stock[mesh.sink] == 0
    paid = P["pages"](bank, loc)
    assert paid.get(str(SOURCE), "") == prefix.get(str(SOURCE), "")
    bids.append(assay(bank, loc))
    return {"bids": bids, "formation": prefix, "books": paid}


def apparatus(width):
    ref, _, closing = design["find"]()
    bases = design["base"]
    nodes = set(ref + closing) | {164, SOURCE}
    for route in bases.values():
        nodes.update(route)
    for _ in range(width):
        nodes |= {v for u in nodes for v in physics["chart"](u)}
    mesh = physics["native_map"](nodes)
    loc = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    return mesh, loc


def acquire(width, intercept=False, survey=False, free=False):
    mesh, loc = apparatus(width)
    bases = design["base"]
    results = {}
    for (sector, sense), guide in bases.items():
        for formation in ("vacant", "direct", "routed", "diverted"):
            for launch, muted in (
                ((2, False),)
                if intercept or survey or free
                else ((2, False), (5, False), (2, True))
            ):
                key = f"{sector}/{sense}/{formation}/{launch}/{int(muted)}"
                results[key] = run(
                    mesh, loc, guide, formation, launch, muted, intercept, survey, free
                )
    return results


if __name__ == "__main__":
    free = "--free" in sys.argv
    if free:
        sys.argv.remove("--free")
    survey = "--survey" in sys.argv
    if survey:
        sys.argv.remove("--survey")
    stop = "--intercept" in sys.argv
    if stop:
        sys.argv.remove("--intercept")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    data = acquire(2, stop, survey, free)
    assert data == acquire(3, stop, survey, free)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / (
        "flight.json.gz"
        if free
        else "guide.json.gz"
        if survey
        else "intercept.json.gz"
        if stop
        else "off_path.json.gz"
    )
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(len(data), path.name, "exposures matched on both patch collars")
