"""Run natural arrivals at 7, then choose the work test from 7's own original."""
import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from random import Random
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import PAIRS, Settlement  # noqa: E402
from opening import prepare  # noqa: E402

SOURCES = (22, 24, 28)
PANEL = (7, 8, 20)
ROUTES = {22:21, 21:6, 6:9, 24:9, 9:4, 4:1, 28:15, 15:10, 10:1, 1:2, 2:7}


def funded(bank, grants):
    cut = bank.credit + bank.debit
    run = reserve(bank, grants)
    advance_reserved(run, grants)
    assert run.settled and run.stock[run.a.sink] == 0
    tape = [run.words(u)[cut[u]:].tobytes().hex() for u in range(38)]
    return run, tape


def pages(bank, u):
    originals = []
    for pair, stamp in zip(PAIRS, bank.page[u], strict=True):
        if stamp:
            tick, author = divmod(int(stamp), 1 << 32)
            originals.append([*pair, author-1, tick])
    return originals


def panel(bank):
    return {str(u): dict(words=bank.words(u).tobytes().hex(), originals=pages(bank,u),
                         marks=bank.known[u].tolist()) for u in PANEL}


def physical(bank):
    return {str(u): dict(stock=int(bank.stock[u]), side=int(bank.hand[u]),
                         mask=int(bank.mask[u]), sent=bank.sent[u].tolist(),
                         credits=int(bank.credit[u]), debits=int(bank.debit[u]))
            for u in PANEL}


def collect():
    visible, sealed = {}, {}
    for priority in ("standard", "reversed"):
        a = prepare(0, placement=1, seed=6274, stock=1, reverse_priority=priority=="reversed")
        doors = [[38 if x == a.sink else int(x) for x in row] for row in a.near[:38]]
        assert sum(a.active) == 38 and {a.bea, 0}.isdisjoint(PANEL)
        stock = np.zeros_like(a.stock)
        hand = a.hand.copy()
        for u, v in ROUTES.items():
            stock[u] = 1
            hand[u] = doors[u].index(v)
        hand[7] = doors[7].index(8)
        assert doors[7][(hand[7] + 1) % 3] == 20
        register = dict(doors=doors, intake=a.priority[:38].tolist(), trials={})
        key = dict(openingSides=hand[:38].tolist(), trials={})
        arms = [(mode,source) for mode in ("common","branch") for source in (*SOURCES,None)]
        Random(6274 + (priority == "reversed")).shuffle(arms)
        for i, (mode, source) in enumerate(arms):
            ticket = chr(ord("A")+i)
            mask = a.mask.copy()
            for u in SOURCES:
                mask[u] = 1
            mask[1], mask[2] = 2, 4
            if mode == "branch":
                mask[9] = mask[15] = 2
                mask[4] = mask[10] = 4
            base = Settlement(replace(a, stock=stock, hand=hand, mask=mask)).advance()
            assert not (base.credit+base.debit).any()
            enrolled, flight = funded(base, {} if source is None else {source:1})
            before = panel(enrolled)
            # The decision uses only a page retained at 7 after the science window.
            adaptive = 2 if [0,1,15,1] in before["7"]["originals"] else 1
            visible_trials, sealed_trials = {}, {}
            for test, grants in (("one",1), ("two",2), ("adaptive",adaptive)):
                bank, action = funded(enrolled, {7:grants})
                visible_trials[test] = dict(grants=grants, panel=panel(bank))
                sealed_trials[test] = action
            register["trials"][ticket] = dict(enrolled=before, continuations=visible_trials)
            key["trials"][ticket] = dict(mode=mode,source=source,initialMask=mask[:38].tolist(),
                                         flight=flight, responseFields=physical(enrolled), tasks=sealed_trials)
        visible[priority], sealed[priority] = register, key
    return visible, sealed


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    for filename, data in zip(("panel.json.gz","key.json.gz"), collect(), strict=True):
        raw = json.dumps(data, separators=(",",":"), sort_keys=True).encode()
        path = HERE / filename
        if args.record:
            with path.open("xb") as out:
                out.write(gzip.compress(raw,mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print("16 source windows and 48 subsequent ordinary work tests.")
