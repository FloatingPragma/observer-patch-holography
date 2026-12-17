"""Check the registered field window and its missing first moments."""

import json
from fractions import Fraction

import numpy as np
from scipy.sparse import csr_matrix

from . import dial_field as d
from . import dial_space as b


def test_core_by_independent_walk_and_smaller_window():
    raw = json.loads(d.guide_scale.OUT.read_bytes())["rows"]["1235"]
    source, taps, den, seq = d.history()
    ports, areas = d.guide_scale.chart(raw, source["holders"][:6])
    p = np.concatenate([ports[h] for h in source["holders"]])
    np.testing.assert_allclose((p / areas) @ p.T / 3, taps[:21, :21] / den, atol=1e-14)
    shorter = d.history(4)[-1]
    assert len(seq) == 12 and len(shorter) == 10
    for (x, m), (y, n) in zip(shorter, seq[:10], strict=True):
        assert np.array_equal(x * n, y * m)
    data = b.load("dial_window")
    assert data["sites"] == d.more(source["holders"])
    assert data["cell_count"] == 174
    assert data["source"] == source


def test_all_changes_by_forward_electric_and_magnetic_steps():
    _, c, areas, m, z = d.window()
    assert c.shape == (764, 174)
    assert np.all(abs(c).sum(0) <= 6 * np.array(areas))
    assert np.all(abs(c).sum(1) <= 2)
    C = csr_matrix(c, dtype=float)
    start = np.zeros((len(c), 10))
    start[z[:, 0]] = d.path().T * z[:, 1, None]
    E = start.copy()
    B = np.zeros((len(areas), 10))
    for y, den in d.history()[-1]:
        B -= C.T @ E / (3 * np.array(areas)[:, None])
        E += C @ B / 3
        np.testing.assert_allclose(
            (E - start)[m[:, 0]] * m[:, 1, None],
            np.array(y / den, dtype=float),
            rtol=0,
            atol=3e-15,
        )


def test_means_lose_a_location_which_squares_see():
    stored = b.load("dial_field")
    assert json.loads(json.dumps(d.run())) == stored
    for i, row in enumerate(stored["receivers"]):
        readings = d.table(i)
        for y in readings:
            assert y[1] + y[3] + y[6] == 3 * y[2]
        z = readings[2]
        vals = [z[j] for j in (1, 3, 6)]
        diff = sum((v - z[2]) ** 2 for v in vals) / 3
        assert diff == Fraction(row["third_stop_square_difference"]) > Fraction(1, 800)
        for size, lim in [(7, 5881), (10, 292893)]:
            assert row["rank_checks"][str(size)]["l1_error_multiplier"] <= lim
