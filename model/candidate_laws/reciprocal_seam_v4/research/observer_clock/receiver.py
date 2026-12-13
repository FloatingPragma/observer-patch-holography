"""A distant electric receiver reads the charge after a separately stopped v4 release."""

from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ....reciprocal_seam.electric import repair_terms
from ...dynamics import Sector
from ...source import check_chart
from ..free_records.box import cli
from ..repair_geometry import spheres
from .action import source


def load(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_bytes())


def read(mounted=False):
    c = check_chart(mounted)
    r = spheres.read(mounted)
    item = next(t for t in load("joint")["levels"][0]["samples"] if t["rank"] == 2)
    assert item["owners"] == [11, 10, 13]
    row = next(t for t in r["levels"][0]["cases"] if t["owners"] == item["owners"])
    assert (
        row["priorities"] == [32, 33]
        and row["sampled_lower"] == 1
        and row["setting"] == 1
    )
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    incidence = sp.zeros(len(chart.seams), chart.faces)
    for i, face in enumerate(chart.curl):
        for j, t in face.items():
            incidence[j, i] = t
    weights = load("weights")
    assert weights["level1"] == c
    k = incidence * sp.diag(*map(sp.Rational, weights["weights"])) * incidence.T
    links = ((10, 11), (10, 13))
    left, right = [chart.index[e] for e in links]
    # Predict all three changes without knowing the chosen launch frequencies.
    candidates = []
    for i, e in enumerate(chart.seams):
        if not set(e).intersection(item["owners"]):
            values = (-3 * k[i, left], sp.Integer(0), -3 * k[i, right])
            separation = min(abs(x - y) for x, y in combinations(values, 2))
            candidates.append((separation, i, values))
    delta, receiver, signature = max(candidates, key=lambda t: t[0])
    assert delta > 0
    law = source.face_step(chart)

    # A rank-one pair can still distinguish three *discrete* settings.
    # What it cannot do is recover two independently variable increments.
    i, j = chart.index[1, 3], chart.index[0, 3]
    assert k[:, i] == -k[:, j] and k[i, i] > 0
    null = [F(0)] * len(chart.seams)
    null[i] = null[j] = 1
    steady, b = source.advance(law, null, [F(0)] * chart.faces)
    assert steady == null and not any(b)
    assert k[left, left] * k[right, right] - k[left, right] ** 2 > 0

    # Use only the signed electric input, never the tag location.
    def acquire(pair):
        u = [F(0)] * len(chart.seams)
        u[left], u[right] = pair
        v, _ = source.advance(law, u, [F(0)] * chart.faces)
        assert u[receiver] == 0 and chart.divergence(u) == chart.divergence(v)
        assert signature.index(u[receiver]) == 1  # parked control always reports zero
        return signature.index(v[receiver])

    t = [x for x in repair_terms(6, 0) if x.collar == repair_terms(6, 0)[0].collar]
    assert len(t) == 2
    records = {}
    for arm in ("full", "erased"):
        s = Sector(links, {10: 5, 11: 4 if arm == "full" else 0, 13: 0}, (0, 0))
        assert s.exterior == (-3, 0, 0)
        prepare = np.zeros(len(s.words), complex)
        for term in t:
            word = tuple(
                v if v != 4 or arm == "full" else 0 for v in (term.left, term.right, 0)
            )
            j = s.words.index(word)
            assert s.fluxes[j] == (term.flux, 0)
            prepare[j] = float(term.amplitude)
        prepare /= np.linalg.norm(prepare)
        decoded = [acquire(f) for f in s.fluxes]
        table = r["predictions"][1]["with_upper" if arm == "full" else "erased"]
        output = []
        for j, n in enumerate(r["waits"]):
            measured = []
            for state, index in ((prepare, 2), (s.launch(), 1)):
                seen = np.bincount(
                    decoded, weights=abs(s.evolve(n, state)) ** 2, minlength=3
                )
                np.testing.assert_allclose(seen, table[j][index], atol=2e-12, rtol=0)
                measured.append(seen.tolist())
            output.append(measured)
        records[arm] = output
    return dict(
        level1=c,
        trial=row,
        receiver=list(map(int, chart.seams[receiver])),
        home_report=list(map(str, signature)),
        minimum_gap=str(delta),
        remote_sites=len(candidates),
        parked=list(map(str, [0, 0, 0])),
        equal_increment_control=[[1, 3], [0, 3]],
        counts=r["waits"],
        arm_order=["coherent", "sharp"],
        position_order=[11, 10, 13],
        records=records,
    )


if __name__ == "__main__":
    cli(read, __file__)
