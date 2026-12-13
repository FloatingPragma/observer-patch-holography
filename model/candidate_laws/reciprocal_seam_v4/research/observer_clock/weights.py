"""How many single-tick electric comparisons determine a face-local response?"""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import sympy as sp

from ....reciprocal_seam.openwave.row_29.forced_step import forced_step as source
from ...source import check_chart
from ..free_records.box import cli


def read(mounted=False):
    record = check_chart(mounted)
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    n, f = len(chart.seams), chart.faces
    c = sp.zeros(n, f)
    dual = nx.Graph()
    for j, column in enumerate(chart.curl):
        for i, sign in column.items():
            c[i, j] = sign
    for (a, _), (b, _) in chart.sides:
        if a != b:
            dual.add_edge(a, b)
    assert c * sp.ones(f, 1) == sp.zeros(n, 1) and c.rank() == f - 1 == 26
    # The signs alternate along a dual breadth-first tree. Every face then
    # has a neighbour of opposite sign. Only the chart enters the settings.
    depth = nx.single_source_shortest_path_length(dual, 0)
    masks = [[int(depth[i] % 2) for i in range(f)], [int(i == 0) for i in range(f)]]
    law = source.face_step(chart)
    design, reports, trials = [], [], []
    for mask in masks:
        e = chart.circuit(dict(enumerate(mask)))
        assert not any(chart.divergence(e).values())
        end, _ = source.advance(law, e, [Fraction(0)] * f)
        assert chart.divergence(e) == chart.divergence(end)
        z = c.T * sp.Matrix(e)
        design.append(c * sp.diag(*z))
        reports.append(sp.Matrix(e) - sp.Matrix(end))
        trials.append(
            dict(
                on_faces=[i for i, t in enumerate(mask) if t],
                electric=list(map(int, e)),
                curl=list(map(int, z)),
                differences=list(map(str, reports[-1])),
            )
        )
    z1, z2 = (trial["curl"] for trial in trials)
    assert all(z1) and any(z2) and not all(z2)
    m = design[0].col_join(design[1])
    y = reports[0].col_join(reports[1])
    assert design[0].rank() == f - 1 and m.rank() == f
    w, free = m.gauss_jordan_solve(y)
    assert free.rows == 0 and m * w == y and min(w) > 0
    # A distinct strictly positive action giving the same first report.
    shift = sp.Matrix([sp.Rational(1, v) for v in z1]) * min(w) / 2
    assert min(w + shift) > 0 and design[0] * shift == sp.zeros(n, 1)
    delta = design[1] * shift
    i = max(range(n), key=lambda j: abs(delta[j]))
    assert delta[i] != 0
    # If the AREA RATIOS are supplied, just one report fixes the common factor.
    profile = sp.Matrix([1 / a for a in chart.areas])
    expected = design[0] * profile
    j = next(i for i, v in enumerate(expected) if v)
    gain = reports[0][j] / expected[j]
    assert gain * profile == w and gain == sp.Rational(1, 9)
    # Predict every unsupplied impulse and compare the result with the
    # independent larger response class recovered without any face weights.
    k = c * sp.diag(*w) * c.T
    for a in range(n):
        pulse = [Fraction(int(a == b)) for b in range(n)]
        end, _ = source.advance(law, pulse, [Fraction(0)] * f)
        assert k[:, a] == sp.Matrix(pulse) - sp.Matrix(end)
    digest = sha256(str(k.tolist()).encode()).hexdigest()
    previous = json.loads(Path(__file__).with_name("action.json").read_text())
    assert previous["kernel_sha256"] == digest and previous["level1"] == record
    assert [list(map(int, e)) for e in chart.seams] == previous["oriented_seams"]
    return dict(
        level1=record,
        probes=trials,
        ranks=[f - 1, f],
        weights=list(map(str, w)),
        rival_change=list(map(str, shift)),
        held_contrast=dict(
            seam=list(map(int, chart.seams[i])), difference=str(delta[i])
        ),
        proportional=dict(seam=list(map(int, chart.seams[j])), gain=str(gain)),
        impulse_entries=n * n,
        kernel_sha256=digest,
    )


if __name__ == "__main__":
    cli(read, __file__)
