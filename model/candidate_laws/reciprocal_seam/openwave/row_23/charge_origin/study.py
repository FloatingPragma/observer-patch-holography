"""Reconstruct the charged floor with same-inventory bills. Test the residual ambiguity."""

from argparse import ArgumentParser
from fractions import Fraction as F
import json
from math import sin, cos
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ....coupled.electric_audit import operator_state_tables
from ...row_04.equal_visit import acquire

FILE = Path(__file__).with_name("result.json")


def calibrate(t, D):
    g = nx.Graph(t.seams)
    assert Q == (0, 1, 1, 1, 0, -3, -3)

    def star(h):
        w = np.full(80, 4)
        w[h] = 5
        w[sorted(g[h])] = [1, 2, 3]
        E = -D[h].copy()
        assert np.array_equal(D @ E, np.take(Q, w))
        return w, E

    # Artificial unequal seam weights. Independent of any inventory.
    weights = np.arange(105) + 106

    def record(E):
        q = D @ E
        v = E * E
        return (
            F(int(sum(v)), 18),
            F(int(weights @ v), 18 * 105),
            F(int(sum(v)), 18) + F(int(q @ q), 72),
        )

    centers = sorted(h for h in g if g.degree(h) == 3)
    rows = []
    misses = []
    for h in centers:
        branches = []
        target = star(h)[1]
        for a in sorted(g[h]):
            for k in sorted(set(g[h]) & set(centers)):
                if k == a or a in g[k]:
                    continue
                w, E = star(k)
                i = t.seams.index(tuple(sorted([h, a])))
                assert w[a] == 4 and w[h] in [1, 2, 3] and E[i] == 0
                swap = swap_term(w[h], w[a])
                w[h], w[a] = swap.left, swap.right
                B = E.copy()
                B[i] += swap.flux * D[h, i]
                assert B[i] == target[i] and np.array_equal(D @ B, np.take(Q, w))
                prices = [b - e for b, e in zip(record(B), record(E))]
                assert prices[0] == prices[2] == F(1, 18)
                branches.append((a, k, prices))
                break
        if len(branches) < 3:
            misses.append(h)
            continue
        fit = [sum(x[2][i] for x in branches) for i in range(3)]
        truth = record(target)
        assert fit[:2] == list(truth[:2]) and truth[2] - fit[2] == F(1, 6)
        rows.append(
            dict(
                center=h,
                tip_and_reference=[[a, k] for a, k, _ in branches],
                unequal_spoke_bills=[str(p[1]) for _, _, p in branches],
                unequal_total=str(truth[1]),
            )
        )
    assert len(rows) == 44 and len(misses) == 9
    return dict(
        covered=rows,
        uncovered=misses,
        common_bill="1/18",
        native_total="1/6",
        contact_inferred="1/6",
        contact_actual="1/3",
    )


def check_marks():
    columns = 0
    for i in range(7):
        for j in range(7):
            for x in (*repair_terms(i, j), swap_term(i, j)):
                assert (Q[i] + x.flux, Q[j] - x.flux) == (Q[x.left], Q[x.right])
                assert sorted([Q[i], Q[j]]) == sorted([Q[x.left], Q[x.right]])
                columns += 1
    charts, words = operator_state_tables()
    q = np.array(Q[1:6])
    jump = q[:, None] - q[None, :]
    total = 0
    active = 0
    for c in charts:
        raw = words @ c
        for batch in (raw, c.conj().T @ raw):
            assert not batch[:, jump % 3 != 0].any()
            active += int(
                np.count_nonzero(np.max(abs(batch[:, abs(jump) == 3]), axis=1) > 1e-10)
            )
            total += len(batch)
    assert active > 0
    return dict(
        local_terms=columns,
        terminal_matrices=total,
        active_weak=active,
        mod_three_violations=0,
    )


def fringe(rate, n):
    return [round((1 + fun(n * rate)) / 2, 12) for fun in (cos, sin)]


def run(mounted=False):
    t, c, _, d, _, digest = acquire.chart(1, mounted)
    D = d.toarray().astype(int)
    assert np.all(D @ c.toarray() == 0)
    assert list(t.owners) == list(range(80))
    i = t.seams.index((12, 16))
    assert not c.toarray()[i].any() and np.count_nonzero(D[12]) == 1
    assert {x.flux for x in repair_terms(6, 0)} == {0, 3}
    delays = [0, 1, 19, 56, 113]
    return dict(
        archive_sha256=digest,
        manifest_sha256=acquire.PINS[0],
        release=acquire.native.RELEASE,
        seed=2026120113,
        calibration=calibrate(t, D),
        marks=check_marks(),
        comparisons=[
            dict(
                records=n,
                bridge=fringe(-1 / 12, n),
                supplied_native=fringe(1 / 36, n),
                supplied_contact=fringe(1 / 18, n),
                uncleared=[0.5, 0.5],
            )
            for n in delays
        ],
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    data = run(opts.mounted)
    if opts.write:
        FILE.write_text(json.dumps(data, indent=2) + "\n")
    assert json.loads(FILE.read_text()) == data
    print(data["marks"], data["comparisons"][3])
