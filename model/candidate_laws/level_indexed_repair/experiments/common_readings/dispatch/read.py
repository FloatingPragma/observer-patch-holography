"""Predict Ada's withheld returns, then audit every dated dispatch in the window."""
import argparse
from bisect import bisect_left
from collections import deque
import ctypes as C
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from journals import PARTNERS, acquire, first_thin, journal, predict, survey
from engine import FIELDS, Settlement, View, native
from paths import Paths, audit
from periods import check
from sensor import references


def matched(bank, partner):
    """Move only the second passive stamp counter, including to same-lane sites.

    The high-level opening requires Bea on the other lane. For the extra
    placements pass the second counter directly to the native service on
    an identical opening. Allocate enough room from the matched word counts.
    """
    if partner == 7:
        trial = bank
    else:
        trial = Settlement(bank.a)
        width = max(int(bank.credit[u]) for u in (0, partner))
        trial.front = np.zeros((2, width), np.int64)
        view = View(*(getattr(trial, key).ctypes.data for key in FIELDS))
        assert native().advance(C.byref(view), bank.a.sink, partner, width, 1, -1) == 0
        assert trial.settled
        for key in ('credit', 'debit', 'tape', 'page', 'sent', 'mask', 'stock', 'hand'):
            assert np.array_equal(getattr(trial, key), getattr(bank, key))
    return [trial.front[i, :trial.credit[u]].tolist() for i, u in enumerate((0, partner))]


def distances(opening):
    d, work = {0: 0}, deque([0])
    while work:
        u = work.popleft()
        for v in map(int, opening.near[u]):
            if v != opening.sink and v not in d:
                d[v] = d[u]+1
                work.append(v)
    return d


def direct_only(books, front):
    # First qualifying direct dispatch on each leg. Compare to any-route returns.
    a, b = books[0], books[7]
    home, away = front[7]
    misses = []
    for s in range(61, 3400):
        j = 1 + bisect_left(home, 1 + bisect_left(away, s))
        if j > 3399:
            continue
        n = bisect_left(a.outgoing[7], s)
        k = bisect_left(b.outgoing[0], b.incoming[0][n]) if n < len(a.outgoing[7]) else None
        direct = int(a.incoming[7][k]) if k is not None and k < len(a.incoming[7]) else None
        if j != direct:
            assert direct is None or j < direct
            misses.append([s, j, direct])
    return misses


def verify_positions(panel, book):
    for u, grants in book.incoming.items():
        for ordinal, received in enumerate(grants, 1):
            for index in (panel.prefixes, panel.immediate, panel.completed):
                assert int(received) in {1+sum(v) for v in index[u, ordinal]}


def run(seed, flipped, archive):
    bank = acquire(seed, flipped)
    launch, predictions, plain, books = predict(bank)
    print('Forecast', seed, flipped, launch, [p['possible'] for p in predictions.values()],
          flush=True)
    donors = {u: bank.words(u) for u in plain.neighbors}
    refs = references(bank.a, donors)
    panels = {'paid': plain}
    for key, extra in (('bea', {7: refs[7]}), ('three', refs)):
        panels[key] = survey(bank.a, donors, first_door=int(bank.words(0)[0] & 7), references=extra)
    counts = {k: p.rank_counts() for k, p in panels.items()}
    print('Unique positions', counts, flush=True)

    # Reveal Ada only after the comparisons above.
    assert first_thin(bank.words(0)) == launch
    books[0] = journal(bank.a, 0, bank.words(0))
    for panel in panels.values():
        verify_positions(panel, books[0])
    front = {p: matched(bank, p) for p in PARTNERS}
    distance = distances(bank.a)
    for p, answer in predictions.items():
        home, away = front[p]
        turn = 1 + bisect_left(away, launch)
        j = 1 + bisect_left(home, turn)
        assert turn == answer['turn'] and j in answer['completed'] and j <= len(home)
        answer.update(receipt=j, full_group=launch + 3*distance[p])
    misses = direct_only(books, front)
    result = dict(seed=seed, reversed_priority=flipped, launch=launch, cases=predictions,
                  tape_sha256=sha256(bank.tape).hexdigest(), rank_counts=counts,
                  direct_misses=misses)
    print('Observed', [p['receipt'] for p in predictions.values()], 'direct misses', misses[:8],
          flush=True)
    if archive:
        # A61 and A64 arrive from Bea in the same slot on consecutive full
        # intakes. The first leg after A61 is A63 -> B64, the return B66 -> A64.
        assert list(books[0].incoming[7][20:22]) == [61, 64]
        assert list(books[7].outgoing[0][20:22]) == [63, 66]
        assert books[0].outgoing[7][21] == 63 and books[7].incoming[0][21] == 64
        claim = {7: None, 513: 900, 1025: None}
        assert panels['three'].forecast(claim) == plain.forecast(claim, immediate=True) == (2691, 2692)
        assert panels['bea'].forecast(claim, immediate=True) == plain.forecast(claim, complete=True) == (2692,)
        assert int(books[0].incoming[513][899]) == 2692
        assert 2698 in books[513].incoming[0] and refs[7][513][2696:2698] == [2679, 2682]
        check(front)
        totals, held, indirect = audit(Paths(books, bank.a), front, launch, refs)
        assert sum(v['calls'] for p, v in totals.items() if p != 7) == 26608
        # An earlier arrival at Bea need not improve Ada's reply. It may
        # have to wait for the very same outgoing issue.
        assert {tuple(s[:2]) for s in misses} <= {tuple(s[:2]) for s in indirect}
        result.update(window=totals, withheld_routes=held, indirect=indirect)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record', action='store_true')
    args = parser.parse_args()
    rows = [run(1477, False, True), run(20270101, False, False), run(20270101, True, False)]
    out = HERE / 'results.json'
    if args.record:
        out.write_text(json.dumps(rows, indent=1)+'\n')
    assert json.loads(out.read_text()) == json.loads(json.dumps(rows))
    print('Dispatch replay agrees.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
