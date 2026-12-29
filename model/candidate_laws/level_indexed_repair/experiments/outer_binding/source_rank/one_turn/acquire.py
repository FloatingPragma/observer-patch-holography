"""Acquire bilateral local ticket books with the native v0.1 debit and receipt."""

import argparse
from collections import Counter, deque
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402
from experiments.local_service.screening.acquire import drain  # noqa: E402


def apparatus(opening):
    seen = {0: 0}
    pending = deque([0])
    while pending:
        u = pending.popleft()
        if seen[u] < 3:
            for v in map(int, opening.near[u]):
                if v != opening.sink and v not in seen:
                    seen[v] = seen[u] + 1
                    pending.append(v)
    return sorted(u for u, r in seen.items() if r < 3), sorted(
        u for u, r in seen.items() if r == 3
    )


def run(seed, edits, doses, all_donors):
    op = prepare(0, seed=seed, stock=1)
    donors, gates = apparatus(op)
    targets = [int(op.near[s, op.hand[s]]) for s in edits]
    assert set(targets) <= set(donors) - set(edits) and len(set(targets)) == len(edits)
    stock = op.stock.copy()
    stock[targets] = 0
    cold = Settlement(replace(op, stock=stock)).advance()
    trials = []
    for donor in donors if all_donors else [0]:
        fresh = donors[(donors.index(donor) + 1) % len(donors)]
        arms = []
        for turned in [False, True]:
            setup = edits if turned else targets
            correct = targets if turned else edits
            budget = Counter(setup + correct + [fresh])
            budget[donor] += doses[-1]
            bank = reserve(cold, budget)
            start = bank.credit + bank.debit

            def phase():
                nonlocal start
                end = bank.credit + bank.debit
                books = {
                    str(u): bank.words(u)[start[u] : end[u]].tobytes().hex()
                    for u in range(op.sink)
                    if start[u] != end[u]
                }
                start = end
                return books

            def deliver(site, count, parked):
                advance_reserved(bank, {site: count}, limit=0)
                drain(bank, site, set(parked))

            # Park the still-vacant setup receivers. Each turn fills one vacancy;
            # drain's all-resident check is performed outside these parked sites.
            for site in setup:
                deliver(site, 1, gates + targets)
            assert (bank.stock[op.active] == 1).all()
            setup_books = phase()
            cuts = []
            paid = 0
            for dose in doses:
                deliver(donor, dose - paid, gates)
                cuts.append(phase())
                paid = dose
            for site in correct:
                deliver(site, 1, gates)
            correction = phase()
            deliver(fresh, 1, gates)
            arms.append(
                dict(setup=setup_books, cuts=cuts, correction=correction, fresh=phase())
            )
            assert not bank.remaining
        trials.append(dict(donor=donor, fresh=fresh, arms=arms))
    return dict(
        seed=seed,
        edits=edits,
        targets=targets,
        gates=gates,
        doses=doses,
        sink=op.sink,
        neighbours=op.near.tolist(),
        receivers=op.priority.tolist(),
        initialHands=op.hand.tolist(),
        openingStock=stock.tolist(),
        trials=trials,
    )


def acquire():
    doses = [*range(1, 65), 1024]
    return [run(seed, [0], doses, True) for seed in (1879, 1901, 2713)] + [
        run(1901, [0, 5], [4], False)
    ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
