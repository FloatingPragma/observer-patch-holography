"""Independent round trips, failure controls and receipt checks."""

import json
import numpy as np
import pytest

from . import (
    paired_screen as p,
    screen_counts as count,
    screen_inputs as src,
    screen_patch,
)


def test_common_registration():
    data = src.read()
    names, links, parity = screen_patch.read()
    home = np.searchsorted(names, data["observers"][1])
    assert names[home] == data["observers"][1] and parity[home] == 1
    # Integrate in reverse port order, then compare even off the terminal set.
    counts = {home: np.zeros(3, dtype=int)}
    stack = [home]
    while stack:
        i = stack.pop()
        for k in [2, 1, 0]:
            j = links[i, k]
            if j < 0:
                continue
            v = counts[i].copy()
            v[k] += 2 * parity[i] - 1
            if j in counts:
                assert (counts[j] == v).all()
            else:
                counts[j] = v
                stack.append(j)
    assert len(counts) == 16581
    for name, *triplet in data["routes"]:
        i = np.searchsorted(names, name)
        assert name == names[i] and (counts[i] == triplet).all()
    assert {name for a, b in data["pairs"] for name in (a, b)} == {
        row[0] for row in data["routes"]
    }


def test_calculated_marks_and_reversal():
    now = p.report()
    old = json.loads(p.OUT.read_text())
    assert old.keys() == now.keys()
    for record in old, now:
        assert record["extract_sha256"] == src.EXTRACT
        assert record["source"]["manifest_sha256"] == src.MANIFEST
        fit = record["pilot"]
        np.testing.assert_allclose(
            fit["gram"], np.diag([3, 1, 1]) / 256, atol=1e-12, rtol=0
        )
        np.testing.assert_allclose(
            fit["relative_eigenvalues"], [-1, 0, 1], atol=3e-9, rtol=0
        )
        np.testing.assert_allclose(
            record["exchange"]["depth_span"], [0.25, 1.75], atol=1e-9
        )
        assert record["exchange"]["best_and_next_distance_error"][1] > 0.0624
        assert max(record["held_max_complex_error"].values()) < 5e-11
        c = record["controls"]
        assert c["shifted_ordinary"] < 3e-11 and c["shifted_reversal"] > 0.37
        assert c["one_isotropic_return_later"] > 0.04 and c["ignore_reversal"] > 0.96
        check = record["electric_test"]
        assert (
            abs(check["one_width_in_port_units"] - np.sqrt(512 * (1 + 1 / np.sqrt(5))))
            < 1e-8
        )
        assert max(check["worst_planar_mark_error"], check["worst_depth_error"]) < 3e-9
        assert check["quarter_width_shift_error"] > 6.8
        sites = record["shared_marks"]
        assert (sites["lower"], sites["upper"], sites["sites"]) == (589, 588, 1177)
        assert (
            sites["repeated_observations"] == 22379
            and sites["worst_discrepancy"] < 2e-11
        )
    np.testing.assert_allclose(
        now["reference_positions"], old["reference_positions"], atol=1e-10
    )


def test_absent_or_false_calibration():
    data = src.read()
    z, rev, later, later_rev, ix = p.measurements(data)
    x, axis, t, fit = p.chart(z[:, :4], ix[:4])
    pilots = rev[ix[[0, -1]]]
    h = fit["lag_per_width"]
    pos, _ = p.orient(x, axis, t, ix, pilots, h)
    # A reversal of both labels and the direction of each transverse axis
    # must have no effect on reconstructed signed depth.
    alt, _ = p.orient(x, -axis, -t[::-1], ix, pilots, h)
    np.testing.assert_allclose(pos, alt, atol=1e-11)
    with pytest.raises(ValueError, match="depth reference"):
        p.orient(x, axis, t, ix, z[ix[[0, -1]], 4], h)
    later_rev[1] += 0.01j
    held, _ = p.forecast(pos, ix, z, rev, later, later_rev, h)
    assert held["later_reversed"] > 0.009
    data["signs"][0][0][2] *= -1
    with pytest.raises(ValueError, match="Electric"):
        p.material(data)


def test_lattice_witness_and_error_bound():
    now = count.report()
    assert now == json.loads(count.OUT.read_text())
    assert now["comparisons_per_lag"] == 70668
    assert now["distinct_checks_per_lag"] == now["distinct_readouts"] == 9194
    assert now["alternative_bounds"]["integer_sum"] < 0.0001
    assert now["alternative_bounds"]["integer_product"] < 0.082
    data = src.read()
    squares, ids, lines = count.panel(data)
    # Independent direct complex multiplication at the proposed width.
    raw = np.array(data["ratios"]) / data["digits"]
    for i in [0, 1]:
        direct = np.sqrt(
            (512 + squares) / (512 * complex(1, 1 + i) ** 2 + squares)
        ).prod(axis=2)
        measured = (raw[:, 2 * i] + 1j * raw[:, 2 * i + 1])[ids]
        assert abs(direct - measured).max() < 1e-13
    for i, n, m in lines.tolist():
        a, b, _, _ = data["ratios"][i]
        assert not count.fits(a, b, data["digits"], n, m + 1, 512, 1)
        assert not count.fits(a, -b, data["digits"], n, m, 512, 1)
    data["ratios"][ids[-1, -1]][2] += 1000
    with pytest.raises(ValueError, match="disagree"):
        count.report(data)


def test_reversal_tie_is_an_honest_ambiguity():
    # Relative depth and centre displacements of the fifth pair coincide.
    x = np.array([[0.0, 0.0, 0.0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]])
    index = np.arange(5)
    t = np.eye(3)[1:]
    pos = x + [0, 0, 3]
    rev = p.predict(pos[[0, 4]] - pos[4] * [1, 1, -1], 1.0)
    with pytest.raises(ValueError, match="Ambiguous depth"):
        p.orient(x, np.eye(3)[0], t, index, rev, 1.0)
