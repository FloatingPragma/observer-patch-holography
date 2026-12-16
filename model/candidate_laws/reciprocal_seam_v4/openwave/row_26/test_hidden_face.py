"""Independent checks of the missing face, the two impulses and the timing control."""

from fractions import Fraction as F
import json

import pytest

from . import hidden_face as hf


def test_record_and_independent_material_sign():
    data = hf.report()
    assert json.loads(json.dumps(data)) == json.loads(hf.OUT.read_text())
    assert [data["cases"][i]["ratio"] for i in ("I", "II")] == ["-1/2", "1/2"]
    assert [data["sensitivity"][n]["nonzero"] for n in ("2", "4")] == [
        [14, 5],
        [5, 14, 7, 1],
    ]
    assert [data["sensitivity"][n]["strict_error"] for n in ("2", "4")] == [
        "9/3583",
        "9/5455",
    ]


def test_rows_for_every_face_and_first_visible_change():
    p = hf.Panel()
    h = p.hidden
    # Rebuild U from boundary currents. Check both identities on a basis.
    for j in p.visible | {h}:
        z = {k: F(k == j) for k in p.visible | {h}}
        e = {}
        for g in z:
            for x, y in p.chart.boundary[g]:
                e[x, y] = e.get((x, y), 0) + z[g]
                e[y, x] = e.get((y, x), 0) - z[g]

        def u(g):
            return 2 * z[g] - sum(e[link] for link in p.chart.boundary[g]) / (
                9 * p.chart.area[g]
            )

        projected = p.differences([z[a] - z[b] for a, b in p.edges])
        for i in p.sides:
            ell, m, a, b, c, d = p.forms(i, projected)
            assert (ell, m) == (z[i] - z[p.ref], u(i) - u(p.ref))
            up = u(p.left) - u(p.outer)
            assert (b, d) == (
                -20 * (z[p.left] - z[p.outer]),
                -9 * (z[p.left] - z[p.outer]),
            )
            assert a - 20 * up == z[i] - z[h] + u(i) - u(h)
            assert c - 9 * up == z[i] - z[h]
        if j == h:
            assert not any(projected.values())
            assert up == F(1, 9)
            # Hidden history h,0,-h,-Uh, observed only on YX at date four.
            rows = [[F()] * len(hf.LINKS) for _ in range(3)] + [[up]]
            assert p.infer(rows) == (0, 0, -1, -1)


def test_forward_field_uses_no_current_prior():
    p = hf.Panel()
    for jumps in ((0, 0), (3, 0), (0, -3), (2, 5), (F(2, 3), F(5, 4))):
        for offset in (0, F(-7, 4)):
            rows, cost = hf.replay(p, "II", offset, jumps=jumps)
            values = p.infer(rows)
            assert values[:2] == jumps
            assert hf.prices(values)[0] == cost
            if not offset:
                assert p.infer(rows[:2]) == values


def test_preparation_and_appointment_are_falsifiable():
    p = hf.Panel()
    rows, cost = hf.replay(p, "I", 3)
    assert p.infer(rows[:2])[:2] == (-6, -3)
    assert p.infer(rows)[:2] == (3, -3)
    assert hf.prices(p.infer(rows))[0] == cost == F(23, 324)
    late, paid = hf.replay(p, "I", delay=True)
    assert p.infer(late)[:2] == (0, 0) and paid != 0
    assert p.infer(late[:2])[:2] == (3, -3)
    with pytest.raises(ValueError, match="dates"):
        p.infer(late[:3])
