"""Collect other readers' dispatched marks without opening Ada's receipt journal."""
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement


def references(opening, payers, reverse=False):
    """One extra passive logger and a matched native settlement per reference.

    A receiver only inspects arriving contacts and the stamp they carry.
    service.c:take transmits known[sender, 1] verbatim, including when Ada
    is the sender. That column cannot change during the sender's issuing
    service. No Ada mark (column 0) or receipt position enters this log.
    """
    reports = {}
    for source in payers:
        bank = Settlement(replace(opening, bea=int(source)))
        marks = {u: [] for u in payers}
        size = dict.fromkeys(payers, 0)
        while not bank.settled:
            bank.advance(limit=1, reverse=reverse)
            for u in payers:
                end = int(bank.credit[u] + bank.debit[u])
                for op in bank.words(u)[size[u]:end] & 7:
                    if op < 3:
                        continue
                    sender = int(opening.priority[u, op - 3])
                    arrival = int(bank.known[sender, 1])
                    prior = marks[u][-1] if marks[u] else 0
                    held = len(marks[u]) + 1 if u == source else max(prior, arrival)
                    marks[u].append(held)
                size[u] = end
                assert (marks[u][-1] if marks[u] else 0) == bank.known[u, 1]
        for u in payers:
            assert np.array_equal(bank.words(u), payers[u])
            assert int(bank.credit[u]) == len(marks[u])
        reports[source] = marks
    return reports


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    from opening import prepare
    from boundary import survey
    for seed in (1477, 20270101):
        for flipped in (False, True):
            a = prepare(4, stock=4, seed=seed, reverse_priority=flipped)
            base = Settlement(a).advance()
            donors = {int(u): base.words(u) for u in a.priority[0]}
            measured = references(a, donors)
            panel = survey(a, donors, first_door=int(base.words(0)[0]) % 8, references=measured)
            total, prefix, immediate, completed = panel.rank_counts()
            assert immediate == completed == total
            print(seed, flipped, (total, prefix, immediate, completed))
