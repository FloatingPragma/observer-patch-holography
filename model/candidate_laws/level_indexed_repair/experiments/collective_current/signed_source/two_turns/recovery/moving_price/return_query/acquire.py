"""Reacquire interrupted and uninterrupted flights and price the catcher's own queries."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import recover as lab

turns = lab.turns
sphere = turns.sphere
U, V = 33358346, 33358363
N = 96


def opening(base, ids, mode):
    if mode == "flight":
        return base
    stock = base.a.stock.copy()
    hand = base.a.hand.copy()
    i = ids[U]
    assert stock[i] == 1 and sphere.chart(U)[hand[i]] == V
    stock[i] = 0
    if mode == "split":
        hand[i] = (hand[i] + 1) % 3
    return sphere.Settlement(replace(base.a, stock=stock, hand=hand)).advance()


def query(base, ids, roster, cup, collect_all):
    i = ids[cup]
    bank = sphere.reserve(base, {i: N})
    replies = []
    for _ in range(N):
        counts = bank.credit + bank.debit
        sphere.advance_reserved(bank, [i])
        assert bank.settled
        changed = (
            np.flatnonzero(bank.credit + bank.debit != counts) if collect_all else (i,)
        )
        raw = {}
        for j in changed:
            u = 2 * bank.a.names[j // 2] + int(j % 2)
            slots = [
                2 * bank.a.names[k // 2] + int(k % 2)
                for k in bank.a.priority[j]
                if k >= 0
            ]
            doors = list(sphere.chart(u))
            assert set(slots) == {v for v in doors if not sphere.drain(v // 2)}
            assert roster.setdefault(str(u), [doors, slots]) == [doors, slots]
            raw[str(u)] = bank.words(j)[int(counts[j]) :].tobytes().hex()
        replies.append(raw)
    return replies


def run(width):
    archive = json.loads(
        gzip.decompress((HERE.parents[2] / "side_contact/books.json.gz").read_bytes())
    )
    settings = []
    rosters = [{}, {}]
    for p in (0, 1):
        base, ids = lab.opening(width, p, 1, archive["reporters"])
        roster = rosters[p]
        for b, cup in enumerate(turns.WITNESSES):
            rows = []
            prep = [
                turns.ARMS[0][1],
                turns.FORKS[1] if b else turns.TASKS[0],
                turns.PAYERS[0][0],
                turns.PAYERS[1][0],
            ]
            banks = {}
            for mode in ("flight", "split", "unturned"):
                banks[mode], setup = turns.stage(
                    opening(base, ids, mode), ids, prep, roster
                )
            independent, only_suffix = turns.stage(banks["split"], ids, [V], roster)
            standards = {}
            for name, reference in (
                ("flight", banks["flight"]),
                ("split", independent),
            ):
                _, standards[name] = turns.stage(
                    reference, ids, archive["reporters"], roster
                )
            silent = [r[str(cup)] for r in query(independent, ids, roster, cup, False)]
            for src, _ in turns.SOURCES:
                row = {"source": src}
                for mode, ready in banks.items():
                    before = ready
                    stages = []
                    for grant in [src] if mode == "flight" else [V, src]:
                        before, receipts = turns.stage(before, ids, [grant], roster)
                        stages.append(receipts)
                    if mode in ("flight", "split"):
                        _, row[mode + "Meter"] = turns.stage(
                            before, ids, archive["reporters"], roster
                        )
                    if mode == "flight":
                        enrolled = next(
                            r
                            for r in archive["exposures"]
                            if (
                                r["priority"],
                                r["contact"],
                                r["right"],
                                r["bystanders"],
                                r["mode"],
                                r["source"],
                            )
                            == (p, 1, b, [0, 0], "science", src)
                        )
                        assert (
                            enrolled["setup"] == setup and enrolled["science"] == stages
                        )
                        full = query(before, ids, roster, cup, True)
                    elif mode == "split":
                        split_query = query(before, ids, roster, cup, True)
                        assert split_query == full and only_suffix == stages[0]
                        reverse, prefix = turns.stage(ready, ids, [src], roster)
                        _, suffix = turns.stage(reverse, ids, [V], roster)
                        assert [prefix, suffix] == stages[::-1]
                        row["reversed"] = [prefix, suffix]
                    else:
                        unturned = [
                            r[str(cup)] for r in query(before, ids, roster, cup, False)
                        ]
                    row[mode] = stages
                row.update(query=full, splitQuery=split_query, unturnedQuery=unturned)
                rows.append(row)
            settings.append(
                dict(
                    priority=p,
                    branch=b,
                    catcher=cup,
                    setup=setup,
                    standards=standards,
                    onlySuffix=only_suffix,
                    onlySuffixQuery=silent,
                    rows=rows,
                )
            )
    return dict(
        rosters=rosters,
        settings=settings,
        reporters=archive["reporters"],
        support=archive["support"],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    data = run(7)
    assert data == run(10)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Both collars agree on the complete and interrupted acquisitions.")
