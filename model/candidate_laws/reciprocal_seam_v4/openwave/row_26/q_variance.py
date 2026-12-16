"""Can paired differences of an independently read field predict every Q slope?"""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from . import q_weights as qw

OUT = Path(__file__).with_suffix(".json")
WORD = ("AD", "AC", "BD", "BC")
LETTERS = (0, 1, -1, 0)


def survey():
    p, h, s, seq = qw.q.run.setup()
    g = p.chart
    trials = {key: qw.fields(g, h, s, seq, key) for key in qw.LOOPS}
    tap = tuple(p.reg["panels"]["Q"]["tap"])
    recv = g.index[tap[::-1]]
    send = g.index[tap]
    ports = [d for d in g.boundary[recv] if g.index[d[::-1]] == send]
    assert len(ports) == 2
    other = next(d for d in ports if d != tap[::-1])
    return p, trials, tap, recv, send, other


def delta(g, a, b):
    e = defaultdict(F, {t: a[t] - b[t] for t in set(a) | set(b)})
    start = e, [F()] * len(g.area)
    return start, qw.q.fb.step(g, start)


def check(g, launches, tap, recv, send, other):
    # Compare every pair without using Q's reply in the prediction.
    pairs = []
    for i, j in combinations(range(4), 2):
        pre, post = delta(g, launches[i], launches[j])
        assert all(pre[0][k] == 0 for k in g.boundary[recv])
        assert post[1][recv] == 0
        flux = -qw.q.fb.outward(other, recv, send, pre, post)
        energy = qw.q.fb.density(g, recv, post)
        assert 2 * flux == energy == post[1][send] ** 2
        assert energy == F(4, 81) * (LETTERS[i] - LETTERS[j]) ** 2
        pairs.append(energy)
    q1 = [qw.q.fb.step(g, (e, [F()] * len(g.area)))[0][tap] for e in launches]
    assert [F(9, 2) * (x - q1[0]) for x in q1] == list(LETTERS)
    return {"Q_offset": q1[0], "pair_incoming_in_chi": pairs}


def report():
    p, starts, tap, r, s, other = survey()
    g = p.chart
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "tap": tap,
        "other_receiving_port": other,
        "sender": g.boundary[s][0],
        "pairs": [(WORD[i], WORD[j]) for i, j in combinations(range(4), 2)],
        "settings": {k: check(g, v, tap, r, s, other) for k, v in starts.items()},
        "U_star": F(4, 81 * 108),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
