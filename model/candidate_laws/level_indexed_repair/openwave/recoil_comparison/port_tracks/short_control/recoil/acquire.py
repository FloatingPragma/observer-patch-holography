"""Acquire paid turn probes on one cold opening, with two local calibration standards."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
driver = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
prepare = driver["prepare"]
Settlement = driver["Settlement"]
funded = driver["funded"]

ARMS = {
    "blank": (4156, None),
    "local": (4156, 4159),
    "A": (4156, 4129),
    "B": (4154, 4156),
    "C": (4156, 4154),
}


def mount(reverse):
    a = prepare(4, seed=6275, placement=1, stock=1, reverse_priority=reverse)
    stocks, hands = a.stock.copy(), a.hand.copy()
    for u in (4159, 4147, 4684, 4152, 4674, 4141):
        stocks[u] = 0
    for u, v in (
        (4129, 4134),
        (4134, 4133),
        (4133, 4156),
        (4156, 4159),
        (4159, 4156),
        (4154, 4159),
        (4147, 4684),
        (4152, 4141),
    ):
        hands[u] = list(a.near[u]).index(v)
        assert a.mask[u] == a.mask[v] == 0
    cold = Settlement(replace(a, hand=hands, stock=stocks)).advance()
    assert cold.settled and not (cold.debit + cold.credit).any()
    return cold


def at(bank, u, roster):
    return funded(bank, {} if u is None else {u: 1}, roster)


def challenge(bank, roster, site):
    probed, words = at(bank, site, roster)
    return dict(
        probe=words,
        load={
            label: at(probed, grant, roster)[1]
            for label, grant in (("0", None), ("1", 4152))
        },
    )


def collect():
    results = {}
    for name, reverse in (("standard", False), ("reversed", True)):
        cold = mount(reverse)
        roster, arms, balanced = {}, {}, {}
        for arm, (primer, source) in ARMS.items():
            primed, early_words = at(cold, primer, roster)
            landed, late_words = at(primed, source, roster)
            first_op = int(landed.words(4159)[0]) % 8
            assert first_op >= 3
            first_payer = int(landed.priority[4159, first_op - 3])
            feedback = 4159 if first_payer == 4154 else 4684
            arms[arm] = dict(
                primer=early_words,
                science=late_words,
                capture={
                    label: at(landed, grant, roster)[1]
                    for label, grant in (("0", None), ("1", 4147))
                },
                probes={
                    str(site): challenge(landed, roster, site) for site in (4159, 4156)
                },
            )
            if arm in ("B", "C"):
                balanced[arm] = landed
                arms[arm]["feedback"] = dict(
                    site=feedback, **challenge(landed, roster, feedback)
                )
        b, c = balanced["B"], balanced["C"]
        from engine import FIELDS

        for field in FIELDS:
            if field != "tape":
                assert np.array_equal(getattr(b, field), getattr(c, field)), field
        assert b.remaining == c.remaining and b.funding_log == c.funding_log
        diff = [
            u
            for u in map(int, np.flatnonzero(b.credit + b.debit))
            if not np.array_equal(b.words(u), c.words(u))
        ]
        assert diff == [4159]
        results[name] = dict(roster=roster, arms=arms, differingBooks=diff)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    data = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Ten preparations and their paid probe continuations reproduced.")
