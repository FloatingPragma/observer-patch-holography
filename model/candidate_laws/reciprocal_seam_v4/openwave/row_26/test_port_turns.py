"""A second membership test, absolute signed positions and a synthetic response."""

from itertools import product
import json
import numpy as np

from . import port_turns as p, paired_screen, screen_inputs
from ..row_27 import mark_fields


def test_all_eight_placements_have_one_origin():
    saved = json.loads(p.OUT.read_text())
    current = p.report()
    for rec in [saved, current]:
        assert rec["eligible_origins_4_7_8"] == [460, 4, 1]
        assert rec["marks"] == [1597166799, 1597170410]
        assert (
            rec["centre"] == 8054 and rec["placements"] == 30 and rec["stations"] == 34
        )
        assert rec["input_sha256"] == screen_inputs.EXTRACT
        assert rec["weights"] == ["1/9"] + ["2/9"] * 4
        assert rec["rank"] == 6 and rec["isotropic_coefficient"] == "2/3"
        np.testing.assert_allclose(
            rec["synthetic_slopes"], [-2 / 3, -2 / 3, -2 / 9, 2 / 3], rtol=0, atol=1e-7
        )
    assert (
        current["reports"] == saved["reports"]
        and current["twice_rotation"] == saved["twice_rotation"]
    )
    data = screen_inputs.read()
    ends = paired_screen.material(data)[np.searchsorted(data["ids"], saved["reports"])]
    centre = ends.mean(axis=2)
    z = np.linalg.norm(ends[:, :, 0] - ends[:, :, 1], axis=2) / 2
    squares = (
        np.sum((centre[:, None] - centre[:, :, None]) ** 2, axis=-1)
        + (z[:, None] - z[:, :, None]) ** 2
    )
    scale = 2 * (1 + 1 / np.sqrt(5))
    assert abs(squares / scale - np.array(saved["blank_squared"])).max() < 1e-11


def test_intersection_by_set_translation():
    data = screen_inputs.read()
    ports, areas = mark_fields.chart()

    def eligible(mark):
        faces = {k for slot in ports[mark] if slot for k in slot}
        return len(faces) == 3 and all(areas[k] > 0 for k in faces)

    locations = p.screen_area.lattice(data)[0]
    table = {
        tuple(row): k
        for row, k, legs in zip(locations, data["ids"], data["pairs"], strict=True)
        if all(map(eligible, legs))
    }
    remaining = set(table)
    for matrix in p.orientations():
        candidates = set()
        for sign in product((-1, 1), repeat=3):
            moves = p.SHAPE @ matrix.T * sign
            # The search used encoded triples. Here use the tuples directly.
            for anchor in remaining - candidates:
                if all(tuple(anchor + v) in table for v in moves):
                    candidates.add(anchor)
        remaining = candidates
    assert [table[x] for x in remaining] == [8054]


def test_normals_and_leave_one_setting_out():
    receipt = json.loads(p.OUT.read_text())
    weights = np.array([1, 2, 2, 2, 2]) / 9
    basis = np.diag([np.sqrt(3), 1.0, 1.0])
    panels = []
    for m in np.asarray(receipt["twice_rotation"]):
        r = basis @ (m / 2) @ np.linalg.inv(basis)
        np.testing.assert_allclose(r @ r.T, np.eye(3), atol=1e-14)
        panels.append(np.eye(3) - np.outer(r[0], r[0]))
    a = np.array(panels).reshape((5, 9)).T
    goal = np.eye(3).ravel() * 2 / 3
    np.testing.assert_allclose(a @ weights, goal, atol=1e-14)
    for i in range(5):
        x = np.delete(a, i, axis=1)
        assert np.linalg.norm(x @ np.linalg.lstsq(x, goal, rcond=None)[0] - goal) > 0.05
