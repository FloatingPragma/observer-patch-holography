"""Read a differential stationary price on only one opening, with the other unread."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from ..ordinary_mass import study as mass
from ...row_13.colour_selection import study as select

HERE = Path(__file__).resolve().parent
WAITS = (1, 24, 120)
OPEN = ((51, 50), (48, 44))
SITES = (51, 50, 48, 44)
MAIN = ((46, 49), (52, 56), (53, 55))


def rnd(x):
    return round(float(x), 10)


def layouts(g):
    """Every connected triple with a given weak site and two other colours."""
    options = []
    for u in (51, 48, 50):
        sites = set(nx.single_source_shortest_path_length(g, u, cutoff=2)) - set(SITES)
        options.append(
            [
                p
                for p in combinations(sorted(sites), 2)
                if nx.is_connected(g.subgraph([u, *p]))
            ]
        )
    for p in product(*options):
        tips = sum(p, ())
        if len(set(tips)) == 6 and {49, 52} <= set(tips):
            yield p


def voltages(m):
    # A contrast potential relative to 48, in work units per additional colour.
    w = m.exact[48] - m.exact[44]
    return [F(int(t), 3 * m.den) for t in w[48] - w]


def fringe(field, writes, steady, n, shifts):
    """Undo the second opening. Trace the first bit without looking at it."""
    r = field.phase**n
    z = 0j
    for b in (0, 1):
        a = field.write @ (b * writes[0])
        v = field.write @ (b * writes[0] + writes[1])
        u = (r - 1) * v
        t = (r - 1) * a
        phase = n * (float(steady[2 * b] - steady[2 * b + 1]) + shifts[b]) / 6
        phase += (abs(v) ** 2 - abs(a) ** 2) @ r.imag + np.vdot(t, u).imag
        z += np.exp(1j * phase - np.linalg.norm(u - t) ** 2 / 2) / 2
    return z


def displace(g, m):
    """Every single-tip replacement, keeping both forced appointments."""
    volts = voltages(m)
    out = []
    for tip in (46, 69):
        empty = set(g) - {tip, 49, 52, 56, 53, 55, *SITES}
        for site in (53, 55, tip, 56):
            items = sorted((volts[site] - volts[i], i) for i in empty)
            assert len(items) == 70
            if site in (53, 55):
                assert items[-1][0] < 0
            out.append(
                dict(
                    first=tip,
                    site=site,
                    least=rnd(items[0][0]),
                    at=items[0][1],
                    most=rnd(items[-1][0]),
                    to=items[-1][1],
                )
            )
    return out


def locality(graph, volts, runs):
    # Differential coefficients of an added static pair price. At distance
    # two only these three colour occupations vary in the conversion region.
    basis = (46, 55, 56)
    assert {
        i
        for i in set.union(*(set(sum(p, ())) for p in runs))
        if not all(i in sum(p, ()) for p in runs)
        and min(nx.shortest_path_length(graph, j, i) for j in (48, 44)) == 2
    } == set(basis)
    # N minus P can vary through L44*C46, L48*C55 and L48*C56.
    costs = (volts[46] - volts[69], volts[55] - volts[73], volts[56] - volts[73])
    matrix = []
    for p in runs:
        old = sum(MAIN, ())
        tips = sum(p, ())
        x = [int(i in tips) - int(i in old) for i in basis]
        assert sum(v * k for v, k in zip(costs, x, strict=True)) == sum(
            volts[i] for i in tips
        ) - sum(volts[i] for i in old)
        matrix.append(x)
    assert np.linalg.matrix_rank(matrix) == 3
    return dict(
        sites=list(basis),
        responses=[rnd(v) for v in costs],
        hold_46_to_69=rnd(volts[46] - volts[69]),
        hold_53_to_73=rnd(volts[53] - volts[73]),
    )


def run(mounted=False):
    prev = (mass.HERE / "result.json").read_bytes()
    earlier = json.loads(prev)
    t, c, a, div, _, sha = mass.tags.loc.src.chart(1, mounted)
    assert (
        sha == earlier["archive_sha256"]
        and earlier["manifest_sha256"] == mass.tags.loc.src.PINS[0]
    )
    field = mass.tags.loc.Field(c.toarray(), a, t.seams, 1)
    D = div.toarray().astype(int).astype(object)
    graph = nx.Graph(t.seams)
    m = mass.tags.Meter(graph)
    assert set(graph[48]) == {44, 51, 52} and set(graph[51]) == {48, 49, 50}
    assert set(graph[44]) == {40, 47, 48}
    volts = voltages(m)
    runs = {}
    for p in layouts(graph):
        tips = sum(p, ())
        assert not set(tips) & {40, 47}
        groups, _, _, records = mass.records(tips, t.seams, graph, D, m)
        assert select.layout(t, tips)[1] == ((0, 1), (2, 3), (4, 5))
        steady = []
        writes = []
        for k in mass.KEYS:
            q, J = records[k]
            steady.append(F(int(q @ m.exact @ q), 18 * m.den))
            writes.append(J)
        assert np.array_equal(writes[3], writes[1] + writes[2])
        signs = [
            [fringe(field, (writes[2], writes[1]), steady, n, shift) for n in WAITS]
            for shift in ((0, 0), (0.1, 0.09))
        ]
        runs[p] = groups, steady, np.array(signs)
    assert len(runs) == 6
    _, base, blank = runs[MAIN]
    rows = []
    differences = []
    for p, (groups, s, z) in runs.items():
        changes = [s[k] - s[k + 1] for k in (0, 2)]
        gain = sum(volts[i] for i in sum(p, ())) - sum(volts[i] for i in sum(MAIN, ()))
        assert all(changes[j] - base[2 * j] + base[2 * j + 1] == gain for j in (0, 1))
        differences.append(gain)

        def voltage(ports):
            q = np.zeros(80, object)
            q[list(sum(ports, ()))] = 1
            q[[51, 48]] = -3
            return F(int((m.exact[48] - m.exact[44]) @ q), m.den)

        assert voltage(p) - voltage(MAIN) == -3 * gain
        if p[1:] == MAIN[1:]:
            prior = earlier["source" if p == MAIN else "control"]
            assert (
                groups == [[a, *sorted((b, c))] for a, b, c in prior["groups"]]
                and rnd(sum(changes) / 2) == prior["mean"]["full"]
            )
        ratios = z / blank
        assert np.min(abs(z)) > 0.85
        assert (
            np.max(abs(ratios - np.exp(1j * np.asarray(WAITS) * float(gain) / 6)))
            < 1e-10
        )
        recovered = 6 * np.angle(ratios[:, -1]) / WAITS[-1]
        assert max(abs(recovered - float(gain))) < 1e-10
        rows.append(
            dict(
                groups=groups,
                drop=rnd(voltage(p)),
                mean=rnd(sum(changes) / 2),
                relative=rnd(gain),
                signs=[[rnd(v.real), rnd(v.imag)] for v in z[0]],
                offset_signs=[rnd(z[1, -1].real), rnd(z[1, -1].imag)],
                measured=rnd(recovered[0]),
            )
        )
    # A displaced control, outside the intact layouts. Same contact signs
    # and writes, but one member of the third pair has moved to 73.
    moved = (MAIN[0], MAIN[1], (73, 55))
    sites = set(sum(moved, ()))
    assert set(graph[51]) - sites - {48} == {50} and set(graph[48]) - sites - {51} == {
        44
    }
    q0 = np.zeros(80, object)
    q0[list(sites)] = 1
    q0[[51, 48]] = -3
    bills = []
    for J in writes:
        q = q0 + D @ J
        bills.append(F(int(q @ m.exact @ q), 18 * m.den))
    read = fringe(field, (writes[2], writes[1]), bills, 120, (0, 0))
    contrast = 6 * np.angle(blank[0, -1] / read) / 120
    assert abs(contrast - float(volts[53] - volts[73])) < 1.0e-10
    assert all(
        nx.shortest_path_length(graph, x, y) > 2 for x, y in product((48, 44), (53, 73))
    )
    # Unknown site prices could add a common offset to every absolute difference.
    # A two-contact interaction at 44 and 46 is a separate observable alternative.
    assert nx.shortest_path_length(graph, 44, 46) == 2
    floor = min(abs(a - b) for a, b in combinations(differences, 2))
    assert floor > F(24, 10000)
    peak = max(differences) - min(differences)
    assert float(peak) * WAITS[-1] / 6 < np.pi
    return dict(
        release=earlier["release"],
        manifest_sha256=earlier["manifest_sha256"],
        archive_sha256=sha,
        prior_sha256=sha256(prev).hexdigest(),
        openings=[list(p) for p in OPEN],
        waits=list(WAITS),
        layouts=rows,
        locality=locality(graph, volts, runs),
        outside=dict(
            moved=[53, 73],
            signs=[rnd(read.real), rnd(read.imag)],
            inferred=rnd(contrast),
        ),
        least_gap=rnd(floor),
        spread=rnd(peak),
        replacements=displace(graph, m),
        shifted_tip_difference=rnd(volts[46] - volts[69] - F(1, 20)),
    )


if __name__ == "__main__":
    raw = json.dumps(run("--archive" in sys.argv), indent=2) + "\n"
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(raw)
    assert path.read_text() == raw
    print("Six arrangements, two clocks, one receiver and all replacements agree.")
