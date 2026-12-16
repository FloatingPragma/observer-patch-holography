"""Compare the local formula with full v4 evolution and an independent time average."""

from fractions import Fraction
import json

import numpy as np
from scipy.linalg import schur

from ...dynamics import Sector
from . import neutral_balance as nb


def test_locality_and_full_stationary_calibration():
    got = nb.receipt()
    assert got == json.loads(nb.OUT.read_text())
    assert got["local_span_and_commutator"] == [[6, 5], [21, 20], [59, 57], [154, 152]]
    assert got["stationary_dimension"] == 22
    assert (got["matched_dimension"], got["matched_b_c_rank"]) == (4, 2)
    # Independent spectral check of the rational projection. One repeated phase.
    d, u = schur(nb.F, output="complex")
    diff = abs(d.diagonal()[:, None] - d.diagonal()[None, :])
    assert (diff < 1e-9).sum() == 22
    held = u @ (nb.pull(u, nb.G) * (diff < 1e-9)) @ u.conj().T
    value = Fraction(got["steady_extension_real_entry"])
    assert value == Fraction(-25340374993, 1323813888285)
    np.testing.assert_allclose(held[5, 14], float(value), rtol=0, atol=1e-12)


def test_all_input_positive_history_and_shorter_control():
    # Pull back terminal questions to a common launch with no prior readings.
    questions, prefix, rows = [], nb.ID, []
    for t in range(6):
        layer = nb.A if t % 2 else nb.B
        live = nb.P[(1 - t % 2) :: 2]
        rows.append(nb.pull(prefix, live))
        if t < 5:
            joint = [nb.ID]
            for p in live:
                joint = [a @ b for a in joint for b in (p, nb.ID - p)]
            questions.extend(nb.pull(prefix, joint))
        prefix = layer @ prefix
    m, walls, i = (
        lambda n: sum(rows[n]),
        lambda n: rows[n][0] + rows[n][2],
        lambda n: rows[n][1],
    )
    history = 2 * walls(1) + m(2) + walls(3) + 2 * i(3) + m(4) + 2 * walls(5)
    np.testing.assert_array_equal(history, nb.Q)
    # Even all five joint parity histograms leave Q undetermined.
    assert nb.flat(questions, 2**30).rank() == 24
    assert nb.flat([*questions, nb.Q], 2**30).rank() == 25
    assert np.vdot(nb.ID[0], nb.G @ nb.ID[0]) == 1 / 2
    assert nb.pull(nb.F, nb.G)[0, 0] == 7 / 8


def test_direct_native_exchange_and_sixth_visit_forecast():
    names = [1370901816, 1370901768, 1370899716, 1370899719, 1370899718, 1370899724]
    order = (1, 3, 0, 2, 4)
    sector = Sector(
        [(names[i], names[i + 1]) for i in order],
        dict(zip(names, (0, 4) * 3, strict=True)),
        [-1] * 5,
    )
    assert sector.layers == ((0, 1), (2, 3, 4))
    assert np.ptp(sector.electric) == 0
    first = sector.launch()
    other = np.eye(20)[sector.words.index(tuple(4 - t for t in sector.initial))]

    def trial(sign):
        rows = []
        for t in range(6):
            psi = sector.evolve(t, (first + sign * other) / np.sqrt(2))
            row = []
            for j in sector.layers[t % 2]:
                amplitude = psi - psi[sector.swaps[j]]
                row.append(np.vdot(amplitude, amplitude).real / 4)
            np.testing.assert_allclose(row, nb.visits(sign)[t], rtol=0, atol=1e-13)
            rows.append(np.asarray(row))
        return rows

    plus, minus = trial(1), trial(-1)
    diff = [p - m for p, m in zip(plus, minus, strict=True)]
    np.testing.assert_allclose(np.concatenate(diff[:3]), 0, atol=1e-13)
    np.testing.assert_allclose(diff[3], [0, -0.5, 0], atol=1e-13)
    predicted = -(2 * diff[3][1] + diff[4].sum()) / 2
    np.testing.assert_allclose([predicted, diff[5][[0, 2]].sum()], 1 / 8, atol=1e-13)
