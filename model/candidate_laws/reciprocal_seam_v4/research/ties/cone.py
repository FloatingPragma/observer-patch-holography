"""Include every earlier material input to the 0--16 comparison in one pass."""

from collections import defaultdict

import networkx as nx
import numpy as np

from ....reciprocal_seam.engine import native_inputs
from ...source import RUNS, SEED, check_chart


def source():
    pin = check_chart()
    with np.load(RUNS / f"level1-seed{SEED}.npz", allow_pickle=False) as data:
        rows = data["primary_rows"]
        q = data["electric"][:, 5].astype(int)
        ports, loads = native_inputs(data["neighbors"], data["reverse"], rows)
    depths = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    events = sorted(
        (int(depths[i, s]), i, j)
        for i, peers in enumerate(ports)
        for s, j in peers
        if i < j
    )
    assert len(events) == pin["enrolled"]
    end = pin["contacts"][1]
    support = set(end["edge"])
    visits = []
    for priority, i, j in reversed(events):
        if priority <= end["priority"] and support.intersection((i, j)):
            visits.append((priority, i, j))
            support.update((i, j))
    visits.reverse()
    # The archived electric meter resolves charge, not which colour.
    labels = {
        i: ({0: 0, 2: 6}[loads[i]] if loads[i] != 1 else {1: 1, 0: 4, -3: 5}[q[i]])
        for i in sorted(support)
    }
    assert visits == [(1, 5, 7), (6, 12, 16), (16, 4, 7), (24, 0, 4), (25, 0, 16)]
    assert labels == {0: 0, 4: 4, 5: 5, 7: 4, 12: 6, 16: 1}
    assert [loads[i] for i in (12, 16, 0)] == [2, 1, 0]
    assert [int(rows[i, 1]) for i in (12, 16, 0)] == [2, 1, 0]
    # Supply a balanced copy retaining every small-side charge and every
    # home load. Confirm the two oriented prices independently by cuts.
    g = nx.Graph((i, j) for _, i, j in events)
    assert len(g) == len(q) and nx.is_connected(g)
    deficit = -int(q.sum())
    for v, count in zip((-3, 0), divmod(deficit, 4), strict=True):
        candidates = [
            i for i, x in enumerate(q) if x == v and loads[i] == 1 and i not in support
        ]
        assert 0 <= count <= len(candidates)
        q[candidates[:count]] = 1
    assert sum(q) == 0
    for a, b, f in ((16, 12, 3), (0, 16, 2)):
        g.remove_edge(a, b)
        side = nx.node_connected_component(g, b)
        assert a not in side and -sum(q[i] for i in side) == f
        g.add_edge(a, b)
    return visits, labels


def run(alternatives, mode, initial, colour=1):
    visits, labels = source()
    labels[16] = colour
    owners = list(labels)
    stock = tuple(labels.values())
    # Only A,B carry a nonzero write in this causal past. The other
    # services remain at fixed charge, so their initial link offsets cancel.
    psi = {(stock, (3, 2), initial, ()): 1}
    for rank, a, c in visits:
        if rank == 6:
            a, c = c, a
        i, j = owners.index(a), owners.index(c)
        edge = {6: 0, 25: 1}.get(rank)
        out = defaultdict(complex)
        for (w, fields, b, tape), z in psi.items():
            f = fields[edge] if edge is not None else 0
            terms = alternatives(w[i], w[j], f, mode)
            if b is not None and any(k * k > f * f + b for _, _, k, _, _ in terms):
                terms = [(w[i], w[j], f, None, 1)]
            for x, y, k, mark, amp in terms:
                after = list(w)
                after[i], after[j] = x, y
                pair = list(fields)
                if edge is not None:
                    pair[edge] = k
                else:
                    assert k == f
                level = None if b is None else b + f * f - k * k
                out[tuple(after), tuple(pair), level, tape + (mark,)] += amp * z
        psi = out
    reports = defaultdict(float)
    for (w, fields, level, tape), z in psi.items():
        tip, mid, home = (w[owners.index(o)] for o in (12, 16, 0))
        strict = tape[-1] is not None and abs(tape[-1][1]) == 2
        if initial is not None:
            assert sum(f * f for f in fields) + level == 13 + initial
        reports[tip, mid, home, *fields, level, strict] += abs(z) ** 2
    assert abs(sum(reports.values()) - 1) < 1e-12
    return [
        dict(
            stocks_12_16_0=[x, y, z],
            field_A_B=[a, c],
            reserve=b,
            strict_at_B=strict,
            probability=round(float(prob), 12),
        )
        for (x, y, z, a, c, b, strict), prob in sorted(reports.items())
        if prob > 1e-13
    ]
