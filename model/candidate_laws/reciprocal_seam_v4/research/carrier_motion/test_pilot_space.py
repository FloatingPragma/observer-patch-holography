"""Independent checks of the detector, tomography, angular and timing tests."""

from itertools import combinations, permutations

import networkx as nx
import numpy as np
import pytest

from . import pilot_checks as checks
from . import pilot_motion as motion
from . import pilot_reader as read
from . import pilot_space as space
from . import return_reader as words
from .flight import spectrum
from .test_motion import same, saved
from .test_return_words import instrument


def generator():
    # Charge plus one per site, including the reference with no tag.
    steps, sites, _ = instrument(words.read(), 2)
    indices = [sites[k] for k in read.NAMES]
    u = np.eye(7, dtype=complex)
    for step in steps:
        u = step[np.ix_(indices, indices)] @ u
    # The all-background reference pays the same link price four times.
    return u * np.exp(4j * sum(e * e for e in [3, 4, -1, 6, -1, 1]) / 108)


def test_recover_from_each_separate_bank():
    tape = read.read()
    c = read.contrasts(tape["calibration"], tape["attempts"])
    exact = generator()
    for i, site in enumerate(read.NAMES):
        u, g, r = read.recover(c[:, i], i)
        assert abs(u - exact).max() < 1e-12
        assert r["least_singular_value"] > 0.42 and read.separated(u, i)
        assert set(g) == {1, -1, 1j, -1j}
        with pytest.raises(ValueError):
            read.recover(0 * c[:, i], i)
        wrong = c[:, i].copy()
        wrong[12, 2] += 0.03
        with pytest.raises(ValueError):
            read.recover(wrong, i)
    assert not read.separated(np.eye(7), 0)
    assert read.sampling(tape)["total_risk"] < 2e-17
    same(read.run(), saved("pilot_reader"))


def test_actual_port_and_veto():
    # Work directly in the tensor product of seven local two-colour codes.
    # Apply the port pass effect including interference with the no-tag arm.
    tape = read.read()
    n = tape["attempts"]
    out = np.array(tape["exit_yes"]) / n
    prior = np.array(tape["prior_hit"]) / n
    assert np.all(out + prior <= 1)
    g = 1j ** np.array(saved("pilot_reader")["inferred_quarter_turns"])
    phases = g[:, None] * 1j ** np.arange(4)
    x = np.zeros((128, 7, 4), complex)
    x[0] = 1 / np.sqrt(2)
    ix = 1 << np.arange(6, -1, -1)
    x[ix] = np.eye(7)[:, :, None] * phases / np.sqrt(2)
    u = generator()
    p = spectrum()[0, :2, :2]
    for t in range(48):
        x[ix] = np.einsum("ab,bjs->ajs", u, x[ix])
        lost = 1 - np.sum(abs(x) ** 2, axis=0)
        for a, i in enumerate(space.OUT):
            y = x.reshape((-1, 2, ix[i], 7, 4))
            passes = np.einsum(
                "...i,...ij,...j->...",
                np.moveaxis(y.conj(), 1, -1),
                p,
                np.moveaxis(y, 1, -1),
            ).real.sum(axis=(0, 1))
            assert abs(passes - out[t, a]).max() < 0.0006
            assert abs(prior[t, a] - lost).max() < 0.0006
        x[ix[space.OUT]] = 0
    assert np.linalg.norm(x[ix]) < 5e-6


def test_unknown_turns_and_no_arrival_times():
    tape = read.read()
    counts = np.array(tape["exit_yes"])
    n = tape["attempts"]
    h, g = space.totals(counts, n)
    # Different time permutations for every detector and source, plus
    # an independent cyclic relabeling of the four settings at each source.
    shuffled = counts.copy()
    for j in range(7):
        for i in range(4):
            shuffled[:, i, j] = np.roll(
                np.roll(counts[:, i, j], i + 3 * j, axis=0), j, axis=-1
            )
    shifted, turn = space.totals(shuffled, n)
    assert np.array_equal(h, shifted) and not np.array_equal(g, turn)
    p, s, c = space.untimed(h)
    assert c["sampling_risk"] < 4e-20 and c["comparison_error_bound"] < 0.24
    assert p.shape == (7, 4) and np.array_equal(p.sum(axis=1), np.zeros(7))
    assert np.linalg.matrix_rank(p) == 3
    assert np.linalg.det(
        (p[[5, 4, 6]] - p[0]) @ (p[[5, 4, 6]] - p[0]).T
    ) == pytest.approx(36)
    assert space.comparisons(p, s) == saved("pilot_space")["clocks"]
    with pytest.raises(ValueError):
        space.totals(np.zeros_like(counts), n)
    same(space.run(), saved("pilot_space"))


def test_gauge_and_nonunique_inputs():
    u = np.round(4 * generator()) / 4
    for phases in [np.arange(7), np.arange(7) ** 2, 3 - np.arange(7)]:
        c = read.rows(u, 2) * 1j**phases
        v, g, _ = read.recover(c, 2)
        assert np.array_equal(g, 1j**phases)
        assert np.array_equal(v, u)
    # With no prepared input family a label and age need not be distinct.
    # A delocalized input has a recoverable field and fails the launch test.
    x = np.array([1, -1, 0, 0, 0, 0, 0]) / np.sqrt(2)
    with pytest.raises(ValueError):
        motion.solve(u, (read.rows(u, 0, 32) @ x)[None], 0)


def test_every_tree_order_and_local_current():
    # Two possible tree shapes, six ordered gates. Check the field formula
    # without using a predicted wiring or any fitted direction vectors.
    for shape in ("BC CD BF DE AB DG", "BC BD BF DE AC DG"):
        tree = nx.Graph([tuple(link) for link in shape.split()])
        order = read.NAMES
        d = np.array(
            [[nx.shortest_path_length(tree, i, j) for j in order] for i in order]
        )
        dual = np.eye(7) - 1 / 7
        want = -dual @ d @ dual / 2
        representatives = {}
        for e in permutations(shape.split()):
            u = checks.gate_product(e)
            representatives.setdefault(tuple(u.ravel()), e)
        for key, e in representatives.items():
            u = np.array(key).reshape(7, 7)
            z = np.linalg.pinv(np.eye(7) - u)
            assert abs(-z.imag - want).max() < 1e-12
            assert abs(z + z.conj().T - dual).max() < 1e-12
            p = -(space.CENTER @ z.imag[space.OUT]).T
            assert np.max(abs(np.ptp(p[:, None] - p, axis=2) - d)) < 1e-12
            # Compare skew against the chronological order at the
            # median of each triple. One incoming, one idle, one outgoing.
            for i, j in combinations(space.END[1:], 2):
                a, b, c = "A", i, j
                route = nx.shortest_path(tree, c, a)
                m = next(v for v in nx.shortest_path(tree, b, a) if v in route)
                ports = [nx.shortest_path(tree, m, v)[1] for v in (c, b, a)]
                seq = [s.replace(m, "") for s in e if m in s]
                h = seq.index(ports[0])
                sign = 1 if (seq[h:] + seq[:h]) == ports else -1
                x, y = np.eye(7)[[order.index(b), order.index(c)]] - np.eye(7)[0]
                assert abs(x @ (z.real - z.real.T) @ y - sign) < 1e-12
    same(checks.run(), saved("pilot_checks"))


def test_angular_and_frequency_controls():
    u = generator()
    f = checks.long_paths(np.round(4 * u) / 4)
    ix = space.OUT
    q = u.copy()
    q[ix] = 0
    # Direct resolvent at many frequencies, independently of the numerator.
    for w in np.linspace(0, 2 * np.pi, 257):
        v = np.exp(1j * w)
        signal = v * u[ix] @ np.linalg.inv(np.eye(7) - v * q)
        den = np.linalg.det(np.eye(7) - v * q)
        for k, (power, re, im) in f["long_numerators_power_real_imag"].items():
            measured = signal[space.END.index(k[1]), read.NAMES.index(k[0])]
            assert abs(measured * den - (re + 1j * im) * v**power) < 1e-12
            assert abs(measured) > 0.039
    w = np.geomspace(0.0001, 100, 500)
    c = np.tanh(0.75 * w) / np.tanh(2.5 * w)
    assert (
        c.min() > 0.3
        and space.angle(space.local(np.round(4 * u) / 4)[0], "A", "F", "E") < 0.224
    )


def test_motion_and_prediction():
    r = motion.run()
    assert motion.freeze() == saved("pilot_forecast")
    same(r, saved("pilot_motion"))
    later = saved("pilot_followup")
    # Reconstruct later trials by composing exact local swaps. No input
    # to the forecast is fitted to any of the later presence counts.
    u = checks.gate_product(("BC", "CD", "DE", "DG", "BF", "AB"))
    expected = np.array(saved("pilot_forecast")["presence"]) / motion.GRID
    for t, (site, age) in enumerate(later["launch_age"]):
        for j, n in enumerate(later["repeats"]):
            theory = (
                abs(np.linalg.matrix_power(u, n + age)[:, read.NAMES.index(site)]) ** 2
            )
            assert abs(theory - expected[t, j]).max() < 5.1e-9
    assert r["future_test"]["max_unrestricted_error"] < 0.00041
    assert r["future_test"]["least_third_singular_value"] > 0.13
    assert r["unrestricted_frames"]["velocity_per_write"] < 0.00015
    assert r["identified_frames"]["mean"] < 1e-12


def test_the_two_tracks_and_the_common_direction():
    from . import pilot_tracks as tracks

    r = tracks.run()
    same(r, saved("pilot_tracks"))
    assert r["trials"][1] == {
        "repeats": 2,
        "ambiguous": 7,
        "both_locate": 101,
        "three_directions": 4,
    }
    x = r["examples"]["ABCDE"]
    assert x["probability_given_start"] == "1/16"
    first, second = x["banks"]
    assert list(first.values()) and first["A"] == "100" and second["B"] == "0001000"
    assert first["C"] == "00010" and second["D"] == "0000100" and first["E"] == "001"
    assert x["directions_field_port"] == [3, 2]
    assert r["examples"]["BCDDG"]["directions_field_port"] == [2, 3]
    d = np.array(x["field_steps"])[[0, 1, 3]]
    assert np.linalg.det(d @ d.T) == pytest.approx(0.25)
    assert np.allclose(np.array(x["active_intervals"]), np.pi / (2 * np.log(3)))
    labels = saved("encounters")["local_program"]
    ports = {(i, j): p for i, row in labels.items() for _, j, p in row}
    assert [[ports[i, j], ports[j, i]] for i, j in tracks.LINKS] == [
        [3, 0],
        [2, 1],
        [8, 10],
    ] * 2
    # Independent dimension count on all seven labelled positions.
    p = np.array(saved("pilot_space")["comparison"]["locations"])
    x = np.array(r["common"]["port_coefficients"])
    assert np.linalg.matrix_rank(np.c_[x, p - p[0]]) == 5
    assert r["common"]["common_scalar_from_A"] == [0, 1, 2, 3, 4, 1, 3]


def test_two_predictions_on_one_observer_sky():
    from scipy.integrate import quad

    from . import inside_overlap, pilot_echo

    r = pilot_echo.run()
    same(r, saved("pilot_echo"))
    # Recreate the sky from the original port exposures. Integrate
    # radial null flight in the static patch independently of atanh.
    cuts = inside_overlap.record(1)
    assert np.allclose(
        cuts, saved("inside_overlap")["cut_delays"][1], atol=1e-12, rtol=0
    )
    for pred in ("D_from_ports", "D_from_field"):
        q = r[pred]
        grid = np.linspace(0.24, 0.26, 41)
        ratios = []
        for x in grid:

            def time(y):
                return quad(lambda t: 2 / (1 - t * t), 0, y)[0]

            ratios.append(time(x * q["radius_ratio"]) / time(x))
        assert np.min(np.diff(ratios)) > 0
        assert ratios[20] == pytest.approx(q["time_ratio"])
        assert [min(ratios), max(ratios)] == pytest.approx(q["ratio_limits"])
    assert r["mark_ratio"] == 1.5
    assert r["disjoint_if_absolute_ratio_error_below"] > 0.175
    assert r["D_from_ports"]["angle_degrees"] == pytest.approx(31.71747441)
    assert r["D_from_field"]["angle_degrees"] == 0


def test_three_surveys_without_a_supplied_radius():
    from .pilot_echo import growth

    for t in np.geomspace(0.001, 5, 101):
        r = np.tanh(np.arange(1, 4) * t)
        out = growth(r[1] / r[0])
        assert abs(out["r1_over_R_squared"] - r[0] ** 2) < 1e-12
        assert abs(out["first_rate_squared"] - np.cosh(t) ** -2) < 1e-12
        assert abs(out["r3_over_r1"] - r[2] / r[0]) < 1e-12
    assert growth(2)["r3_over_r1"] == 3
    assert abs(growth(32 / 17)["r3_over_r1"] - 49 / 19) < 1e-13
    assert np.sqrt(3) - growth(np.sqrt(2))["r3_over_r1"] > 0.2
    with pytest.raises(ValueError):
        growth(2.01)
