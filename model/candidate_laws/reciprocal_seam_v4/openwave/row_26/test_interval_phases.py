"""Independent event DAG and finite calibration controls."""

import json
from fractions import Fraction as F

import networkx as nx

from . import interval_phases as ip


def test_chains_and_counts():
    result = ip.report()
    assert json.loads(json.dumps(result)) == json.loads(ip.OUT.read_text())
    assert result["matched"]["X"]["outer_shells"] == [1, 2, 2, 1, 0]
    assert result["matched"]["3"]["outer_shells"] == [3, 2, 1, 0, 0]
    assert result["matched"]["4"]["outer_shells"] == [2, 3, 1, 0, 0]
    dag = nx.DiGraph()
    for t in range(54, 80):
        for h in ip.SITES:
            dag.add_edge((t, h), (t + 1, h))
        for i, j in result["calendar"][t % 3]:
            dag.add_edge((t, i), (t + 1, j))
            dag.add_edge((t, j), (t + 1, i))
    for root in ip.SITES:
        for lo in range(54, 57):
            a = (lo, root)
            for hi in range(lo, lo + 19):
                b = (hi, root)
                expected = ({a} | nx.descendants(dag, a)) & ({b} | nx.ancestors(dag, b))
                assert ip.counts(result["calendar"], root, lo, hi) == [
                    sum(v == h for _, v in expected) for h in ip.SITES
                ]


def test_calibrated_windows():
    # Synthetic grid. Match the cumulative amount through d=1, change the rim.
    def read(sizes, rates, reference):
        values = [
            sum(
                v * r * 3 * max(k - d, 0)
                for d, (v, r) in enumerate(zip(sizes, rates, strict=True))
            )
            for k in (1, 2, 3)
        ]
        a, b, c = values
        return F(b - a, 3 * reference), F(c - 2 * b + a, 3 * reference)

    a = read([2, 3, 4], [5, 5, 5], 5)
    b = read([1, 4, 3], [7, 7, 7], 7)
    assert (a, b) == ((5, 4), (5, 3))
    # Local changes in exposure can reverse the sign, even with unchanged
    # reference and identical counts for every nested interval.
    assert read([1, 4, 6], [7, 7, F(7, 2)], 7) == b
