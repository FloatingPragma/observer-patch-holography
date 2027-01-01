"""Locate Ada's paid issues behind the first qualifying partner intake."""
from bisect import bisect_left
from collections import Counter
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
transfer = run_path(str(HERE / 'reorder.py'))
R = transfer['R']
intake = transfer['intake']


def provenance(bank, books, paths, labels):
    """Match Ada's issues to receipts, then trace every attainable priority tie."""
    op = bank.words(0) & 7
    orders = op[op < 3]
    credits = np.cumsum(op >= 3)[op < 3].tolist()
    launches = {}
    for v, sends in books[0].outgoing.items():
        ranks = np.flatnonzero(orders == list(bank.a.near[0]).index(v)).tolist()
        for rank, credit, j in zip(ranks, sends, books[v].incoming[0], strict=True):
            q = paths.start[v] + int(j)
            assert credits[rank] == credit == paths.paid[q]
            launches[q] = rank

    @cache
    def receipt_positions(u):
        return np.flatnonzero((bank.words(u) & 7) >= 3)

    @cache
    def roots(q):
        """Return launch indices and whether at least two paths suffice."""
        if q in launches:
            return frozenset([launches[q]]), False
        sent = paths.paid[q]
        mark = labels[sent]
        assert mark > 0
        u = bisect_left(paths.start, sent) - 1
        first = bisect_left(labels, mark, paths.start[u]+1, sent+1)
        # Once a stamp is held, a later intake cannot replace it by a tie.
        pos = receipt_positions(u)
        end = first
        while end < sent and pos[end-paths.start[u]] == pos[end-paths.start[u]-1]+1:
            end += 1
        inputs = [i for i in range(first, end+1) if labels[paths.paid[i]] == mark]
        return combine(inputs)

    def combine(inputs):
        assert inputs
        issues = set()
        multiple = len(inputs) > 1
        for i in inputs:
            earlier, tied = roots(i)
            issues.update(earlier)
            multiple |= tied
        return frozenset(issues), multiple

    return credits, launches, combine


def records(reverse, expected):
    bank = R['acquire'](1477, reverse)
    assert sha256(bank.tape).hexdigest() == expected
    books = {int(u): R['journal'](bank.a, u, bank.words(u))
             for u in np.flatnonzero(bank.a.active)}
    paths = R['Paths'](books, bank.a)
    labels = paths.marks(0)
    credits, launches, combine = provenance(bank, books, paths, labels)
    own = intake(bank.words(0))
    rows, stats, direct = {}, Counter(), Counter()
    for x in R['PARTNERS']:
        peer = intake(bank.words(x))
        home, away = paths.row(paths.marks(x), 0), paths.row(labels, x)
        if x == 7:
            assert list(home) == bank.front[0, :len(home)].tolist()
            assert list(away) == bank.front[1, :len(away)].tolist()

        def winner(mark):
            # Native take() updates only for a strict improvement.
            pos = bisect_left(away, mark)+1
            step = paths.trace(labels, 0, mark, x, pos)[0]
            _, _, sent, v, j = step
            rank = launches[paths.start[v]+j]
            assert credits[rank] == sent == mark
            return rank

        for s in range(61, 3400):
            m = bisect_left(away, s)+1
            j = bisect_left(home, m)+1
            if j > 3399:
                continue
            a = own[j-1][0]
            lo, hi = peer[m-1]
            assert bisect_left(home, lo) == bisect_left(home, hi) == j-1
            hits = [paths.start[x]+i for i in range(lo, hi+1)
                    if labels[paths.paid[paths.start[x]+i]] >= s]
            assert hits[0] == paths.start[x]+m
            k, newest = away[m-1], away[hi-1]
            first = bisect_left(credits, s)
            assert s <= credits[first] <= k <= newest < a
            issue, latest = winner(k), winner(newest)
            if x == 7:
                # Restrict both legs to Ada and Bea's direct payments.
                n = bisect_left(books[0].outgoing[7], s)
                turn = int(books[7].incoming[0][n])
                reply = bisect_left(books[7].outgoing[0], turn)
                arrival = int(books[0].incoming[7][reply])
                assert m <= turn and j <= arrival
                direct['calls'] += 1
                direct['later_turn'] += int(turn != m)
                direct['later_reply'] += int(arrival != j)
                direct['later_reply_group'] += int(own[arrival-1][0] != a)
                continue
            issues, multiple = combine(hits)
            stamps = {credits[i] for i in issues}
            roots, ties = combine([hits[0]])
            closing = frozenset(i for i in issues if credits[i] == newest)
            assert issue in roots and latest in closing
            assert {credits[i] for i in roots} == {k}
            assert stamps == {labels[paths.paid[q]] for q in hits}
            stats.update(calls=1, first_issue_absent=int(first not in issues),
                         closing_several_issues=int(len(closing)>1),
                         several_hits=int(len(hits)>1), several_marks=int(len(stamps)>1),
                         several_issues=int(len(issues)>1), several_paths=int(multiple),
                         receipt_several_issues=int(len(roots)>1), receipt_several_paths=int(ties),
                         later_issue=int(issue!=first), later_credit=int(k!=credits[first]))
            rows[x, s] = (m, j, k, issue, latest, (lo, hi, a, newest, first, issues, closing))
    return rows, stats, direct


def run():
    prior = json.loads((HERE / 'results.json').read_bytes())[0]
    reversal = json.loads((HERE / 'reorder.json').read_bytes())
    old, summary, direct = records(False, prior['tape_sha256'])
    new, flipped, control = records(True, reversal['reversed_tape'])
    assert old.keys() == new.keys() and len(old) == 26608
    change, waits, spans, examples = Counter(), {}, {}, {}
    for (x, s), (m, j, k, issue, latest, group) in old.items():
        mr, jr, kr, ir, lr, other = new[x, s]
        assert group == other
        lo, hi, a, newest, first, issues, closing = group
        change.update(partner_receipt=int(mr!=m), ada_receipt=int(jr!=j),
                      first_mark=int(kr!=k), first_issue=int(ir!=issue),
                      closing_issue=int(lr!=latest))
        for name, stamp in [('ordinary', k), ('reversed', kr), ('close', newest)]:
            waits.setdefault(name, Counter())[stamp-s] += 1
            spans.setdefault(name, {}).setdefault(x, []).append(a-stamp)
        if (x, s) in [(25, 2439), (25, 2687)]:
            examples[s] = dict(partner=x, return_start=a, first_eligible=first+1,
                               first_issues=sorted(i+1 for i in issues),
                               ordinary=[issue+1, k], reversed=[ir+1, kr], newest=newest)
    for key, ref in [('partner_receipt','turn_changed'), ('ada_receipt','arrival_changed')]:
        assert change[key] == sum(p[ref] for p in reversal['partners'].values())
    return dict(ordinary=summary, reversed=flipped, changed=change, examples=examples,
                bea=dict(ordinary=direct, reversed=control),
                waits={name: [w[i] for i in range(max(w)+1)] for name,w in waits.items()},
                spans={name: {x: [min(t), max(t)] for x,t in groups.items()}
                       for name,groups in spans.items()})


if __name__ == '__main__':
    if not __debug__ or sys.argv[1:] not in ([], ['--record']):
        raise SystemExit("Use assertions. --record writes a new archive.")
    result = run()
    print(result)
    raw = json.dumps(result, indent=2, sort_keys=True)+'\n'
    path = HERE / 'launch.json'
    if sys.argv[1:]:
        with path.open('x') as stream:
            stream.write(raw)
    assert raw == path.read_text()
