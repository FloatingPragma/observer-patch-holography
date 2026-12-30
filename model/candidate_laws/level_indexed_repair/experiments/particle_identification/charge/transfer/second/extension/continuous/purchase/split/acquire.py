"""Supply a second amount when Y has paid on its first visit."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
parent = run_path(str(HERE.parent / "acquire.py"))
lab, physical, Y = (parent[k] for k in ("lab", "physical", "Y"))
prices = lab["base"]["common"]["prices"]


def purchase(bank, ids, names, first, second, inspect=None):
    u = ids[Y]
    trial = physical.reserve(bank, [u] * (first + second))
    physical.advance_reserved(trial, [u] * first, limit=0)
    cuts = []
    while not cuts:
        assert not trial.settled
        if entries := parent["step"](trial, names):
            cuts.append(entries)
    assert str(Y) in cuts[0]
    if inspect:
        inspect(trial)
    if second:
        physical.advance_reserved(trial, [u] * second, limit=0)
    while not trial.settled:
        if entries := parent["step"](trial, names):
            cuts.append(entries)
    if inspect:
        inspect(trial)
    return cuts


def run(width):
    archive = {}
    for order in (0, 1):
        cold, ids, panel = lab["apparatus"](width, order, Y)
        names = {i: u for u, i in ids.items()}
        ball = {Y}
        removals = {"full": set(), "gap": {32674305}}
        for radius in range(1, 4):
            ball |= {
                v for u in ball for v in physical.chart(u) if not physical.drain(v // 2)
            }
            if radius >= 2:
                removals[str(radius)] = set(panel) - ball
        ring = {
            v for u in ball for v in physical.chart(u) if not physical.drain(v // 2)
        } - ball
        removals["ring"] = ring
        for source in parent["sources"]:
            grant = [ids[source]]
            caught = physical.reserve(cold, grant)
            physical.advance_reserved(caught, grant, limit=0)
            catch = []
            while not caught.credit[ids[Y]]:
                assert not caught.settled
                if entries := parent["step"](caught, names):
                    catch.append(entries)
            assert not caught.settled and caught.stock.max() == 1
            sweep = {
                f"{a}+{n - a}": purchase(caught, ids, names, a, n - a)
                for n in range(1, 15)
                for a in range(1, n + 1)
            }
            tests = {}
            for name, sites in removals.items():
                bank = caught
                if sites:
                    # Held copy at capture. Withdraw residents, preserve every door.
                    stock = caught.stock.copy()
                    for u in sites:
                        stock[ids[u]] = 0
                    bank = physical.Settlement(
                        replace(
                            caught.a,
                            stock=stock,
                            hand=caught.hand.copy(),
                            mask=caught.mask.copy(),
                        )
                    ).advance()
                    assert not np.any(bank.credit + bank.debit)
                tabs = []

                def inspect(sample):
                    tabs.append(prices(sample, ids, panel, {}, through_cost=True))

                inspect(bank)
                tickets = purchase(bank, ids, names, 1, 13, inspect)
                tests[name] = dict(prices=tabs, tickets=tickets)
            archive[f"{order}/{source}"] = dict(catch=catch, sweep=sweep, tests=tests)
    return archive


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    data = run(4)
    assert data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("630 funding schedules and 30 priced trials agree across both collars.")
