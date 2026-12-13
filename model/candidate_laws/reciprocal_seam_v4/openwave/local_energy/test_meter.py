"""Independent reduced graph Laplacian, support, cancellation and mixture checks."""

from pathlib import Path
import json

import networkx as nx
import sympy as sp

from ...runner import check
from ..joint_field.vacuum import source
from . import meter
from .reach import matrices


def receipt():
    return json.loads(Path(meter.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(meter.read(), receipt())


def test_grounded_laplacian_and_local_write():
    c = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    d = sp.zeros(len(c.owners) - 1, len(c.seams))
    # Remove the potential at 0. This calculation uses no faces or areas.
    for i, (a, b) in enumerate(c.seams):
        if a:
            d[a - 1, i] = 1
        if b:
            d[b - 1, i] = -1
    static = d.T * (d * d.T).inv() * d
    chart, div, k, _ = matrices()
    assert c.seams == chart.seams
    assert static == meter.longitudinal(chart, div, k)
    bridges = {tuple(sorted(e)) for e in nx.bridges(nx.Graph(c.seams))}
    assert sorted(bridges) == list(map(tuple, receipt()["bridges"]))
    circuits = [i for i, e in enumerate(c.seams) if e not in bridges]
    assert all(static[i, j] != 0 for i in circuits for j in circuits)
    a, b = c.index[10, 11], c.index[10, 13]
    for r in circuits:
        assert static[r, a] != static[r, b]
    # A single immediate write changes only its own seam. Projecting that
    # change on the transverse space cancels its entire remote static term.
    remote = c.index[6, 20]
    for j in (a, b):
        write = 3 * sp.eye(len(c.seams))[:, j]
        transverse = write - static * write
        assert (div * transverse).is_zero_matrix
        assert transverse[remote] == -3 * static[remote, j] != 0
        assert (write - k * write)[remote] == 0
        assert (write - k * write)[c.index[0, 3]] != 0


def test_pair_sees_mixtures_missed_by_one():
    data = receipt()
    r = data["widest"]
    s = data["strongest_centre"]
    assert r["seam"] == [33, 35] and s["seam"] == [38, 77]
    values = sp.Matrix([list(map(sp.Rational, t["offsets"])) for t in (r, s)])
    p = sp.Matrix(list(map(sp.Rational, data["invisible_mix_at_widest"])))
    assert p[0] == 0 and min(p[1:]) > 0 and sum(p) == 1
    h = sp.Rational(data["two_meter_margin"])
    assert (values * p)[0] == 0 and (values * p)[1] >= h
    # Each launch has a row with all other offsets on one side.
    for start, (row, sign) in enumerate(((1, 1), (0, -1), (0, 1))):
        for end in range(3):
            if end != start:
                assert sign * (values[row, end] - values[row, start]) >= h
    assert values[:, 1:].det() != 0
