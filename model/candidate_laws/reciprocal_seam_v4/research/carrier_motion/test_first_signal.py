"""Independent replay of the two stopping clocks through v4 Hamiltonians."""

import json
from fractions import Fraction as F

import numpy as np
from scipy.linalg import expm

from . import collision_paths
from . import collision_source as src
from . import signal_comparison as report
from . import signal_counts as counts
from . import signal_forecast as forecast
from . import signal_reader as sr
from .registration import HERE, digest


def detector(path, ranks, tags, monitor=(True, True)):
    # Coherent columns use opposite orders of the two inputs.
    s = src.sector(path, ranks, [1, tags[0], 1, tags[1], 1])
    assert np.count_nonzero(s.fluxes) == 0
    layers = [[tuple(s.edges[j]) for j in g] for g in s.layers]
    assert layers == [
        [(path[1], path[2])],
        [(path[2], path[3]), (path[0], path[1])],
        [(path[3], path[4])],
    ]
    maps = [expm(-1j * s._generator(g)) for g in s.layers]
    at = {v: s.owners.index(v) for v in path}
    inputs = np.stack([s.launch()] * 2, axis=1)
    if tags == (2, 3):
        y = list(s.initial)
        a, b = at[path[1]], at[path[3]]
        y[a], y[b] = y[b], y[a]
        inputs[:, 1] = 0
        inputs[s.words.index(tuple(y)), 1] = 1
    masks = [
        np.array([word[at[site]] > 1 for word in s.words])
        for site in (path[0], path[-1])
    ]
    branches = {(6, 6): inputs}
    for visit in range(6):
        for k, matrix in enumerate(maps):
            out = {}
            for clocks, wave in branches.items():
                next_wave = matrix @ wave
                if k == 0 or clocks[k - 1] != 6 or not monitor[k - 1]:
                    out[clocks] = next_wave
                    continue
                for sense in (False, True):
                    keep = masks[k - 1] == sense
                    v = next_wave * keep[:, None]
                    if np.any(v):
                        label = list(clocks)
                        if sense:
                            label[k - 1] = visit
                        out[tuple(label)] = v
            branches = out
    effects = np.zeros((7, 7, 2, 2), complex)
    for clocks, wave in branches.items():
        effects[clocks] = wave.conj().T @ wave
    return effects


def guide():
    chart = collision_paths.read()
    k = chart["versions"].index(0)
    path = chart["line"][k : k + 5]
    ranks = [s[6] for s in chart["seams"][k : k + 4]]
    return chart, path, ranks


def test_calibration_and_signed_terms():
    chart, path, ranks = guide()
    meta, cal, _ = sr.load()
    assert meta["manifest_sha256"] == chart["manifest_sha256"]
    assert meta["observers_A_to_E"] == path and meta["priority"] == ranks
    for i, tags in enumerate(((1, 1), (2, 1), (1, 2), (2, 2), (2, 3))):
        effects = detector(path, ranks, tags)
        assert report.error(effects[..., 0, 0] - cal[i]) < 1e-13
    assert report.error(effects[..., 1, 1] - cal[-1]) < 1e-13
    assert report.error(effects[..., 0, 1] - (cal[-2] - cal[-1])) < 1e-13
    # Ignoring the other clock is different from not opening it.
    for end in range(2):
        unobserved = detector(path, ranks, (2, 3), (end == 0, end == 1))
        actual = sr.local(unobserved[..., 0, 0], end)
        assert report.error(actual - sr.local(cal[-1], end)) > 1e-3


def test_all_clock_tapes():
    chart, _, _ = guide()
    for file, stops in ((sr.SOURCE, (3, 7)), (sr.LATER, (11, 15, 19, 23))):
        meta, cal, panels = sr.load(file)
        arms = [src.taps(a, stops) for a in chart["arms"]]
        for data, keys in zip(panels, meta["panels"], strict=True):
            x, y = [np.stack([a[k] for k in keys]) for a in arms]
            for k in [0, 1]:
                if k:
                    gate = np.diag([0.5, 1])
                    x, y = [src.transmit(a, gate) for a in (x, y)]
                m, n = 1 - x[:, 0, 0].real, 1 - y[:, 0, 0].real
                prod = np.outer(m, n)
                same = np.einsum("iab,jba->ij", x[:, 1:, 1:], y[:, 1:, 1:]).real
                inferred = np.stack(
                    [
                        np.outer(1 - m, 1 - n),
                        np.outer(m, 1 - n),
                        np.outer(1 - m, n),
                        same,
                        prod - same,
                    ],
                    axis=2,
                )
                assert report.error(data[k] - sr.joint(inferred, cal)) < 4e-14


def test_order_control():
    # Compute reachability with a separate transitive closure.
    order = report.partial_order()
    names = order["event_order_for_display"]
    assert names == ["BC", "AB", "CD", "DE"] * 6
    n = len(names)
    closure = np.zeros((n, n), bool)
    for i, col in enumerate(names):
        for j in range(i):
            if set(col) & set(names[j]):
                closure[i, j] = True
                closure[i] |= closure[j]
    for i, cited in enumerate(order["cited_events_zero_based"]):
        parents = np.zeros(n, bool)
        parents[cited] = True
        assert np.array_equal(closure[i], parents | closure[parents].any(axis=0))
    assert closure.sum() == 254 and int(order["admissible_orders"]) == 19601
    assert not closure[2, 1] and closure[5, 2] and not closure[1, 2]
    # Incident entries counted by A and E. A and E first see a
    # possible difference in the second and third visits, respectively.
    _, cal, _ = sr.load()
    for end, (power, slope, which) in enumerate(((23753, 541, 2), (84341, 83, 3))):
        rates = sr.local(cal, end)
        costs = rates @ np.minimum(5, np.arange(1, 8))
        assert F(costs[3]) == F(power, 8192 if end == 0 else 32768)
        assert F(costs[4] - costs[3]) == F(slope, 4096)
        assert np.array_equal(rates[3, : which - 1], rates[4, : which - 1])
        assert rates[3, which - 1] != rates[4, which - 1]
        assert rates[3, 0] == rates[4, 0] > 0


def test_ranging_and_forecast():
    frozen = json.loads(forecast.FILE.read_bytes())
    assert frozen["training_sha256"] == digest(sr.SOURCE)
    assert (
        report.error(np.array(frozen["forecasts"]) - forecast.run()["forecasts"])
        < 1e-10
    )
    actual = report.run()
    saved = json.loads((HERE / "signal_comparison.json").read_bytes())
    for key in (
        "early_sha256",
        "later_sha256",
        "forecast_sha256",
        "angular_sha256",
        "pair_sha256",
        "calibration",
        "contacts",
    ):
        assert actual[key] == saved[key]
    assert actual["forecast"]["pair_choices"] == 324
    for r in actual["forecast"]["per_receiver"]:
        assert r["max_joint_error"] < 2.4e-10 and r["max_local_error"] < 2e-10
    for r in actual["forecast"]["same_initial_position"]:
        assert r["write"] == 15 and r["right"] == 8 and r["half_spread"] > 0.0009
    assert actual["change_of_centre_cosh_error"] < 2.3e-8
    for a, b in zip(actual["fits"], saved["fits"], strict=True):
        agree = a["first_to_second"]
        assert agree["orthogonality_error"] < 4e-7
        assert agree["max_position_error"] < 1e-7 and agree["max_velocity_error"] < 2e-8
        assert agree["max_cosh_error"] < 2e-8
        for x, y in zip(a["receivers"], b["receivers"], strict=True):
            assert x["initial_volume_squared"] > 0.00009
            assert x["displacement_volume_squared"] > 0.00003
            assert report.error(np.array(x["positions"]) - y["positions"]) < 1e-8
            record = x["prior_to_clock_comparison"]
            assert record["max_held_out_squared_distance_error"] < 2e-7
            assert record["max_error_at_other_observer"] < 5e-13
            assert record["max_joint_error"] < 5e-13
            assert record["max_joint_factorization_error"] > 0.02
    for row in actual["surface_and_collision"]:
        assert row["max_angular_cosh_error"] < 2e-8
        assert row["max_pair_frequency_error"] < 1.1e-9
        assert row["max_spectral_error"] < 1.5e-7


def test_count_bounds():
    receipt = json.loads((HERE / "signal_counts.json").read_bytes())
    assert receipt["source_sha256"] == digest(sr.SOURCE)
    assert receipt["risk_bound"] < 1.3e-11
    _, cal, _ = sr.load()
    records = np.array(receipt["counts"])
    assert np.all(records >= 0) and (records.sum(axis=(2, 3)) == counts.TRIALS).all()
    for k in (0, 1):
        four = counts.reports(cal, records, k, counts.TRIALS)
        six = counts.reports(cal, records, k, counts.TRIALS, tuple(range(6)))
        assert four == receipt["clocks"][k] and six == receipt["all_six"][k]
        assert four["position"][1] < 0 and (four["displacement"][1] < 0) == (k == 0)
        assert six["position"][1] < 0 and six["displacement"][1] < 0


def test_intrinsic_frames_and_omitted_transformation():
    from . import signal_frames

    result = signal_frames.run()
    saved = json.loads((HERE / "signal_frames.json").read_bytes())
    assert result["source_sha256"] == saved["source_sha256"]
    for fitted, prior in zip(result["charts"], saved["charts"], strict=True):
        values = fitted["cross_check"]
        assert values["cosh_outside_references"] < 1.2e-7
        assert values["unit_defect"] < 1.2e-7
        assert values["orthogonality_at_start"] < 4e-8
        assert abs(values["four_initial_determinant"] + 0.001946367) < 1e-8
        assert values["start_spread"] < 1e-10
        assert report.error(np.array(fitted["bearing"]) - prior["bearing"]) < 2e-7
        assert (
            report.error(
                np.array(fitted["tangent_per_write"]) - prior["tangent_per_write"]
            )
            < 1e-8
        )
        assert (
            report.error(np.array(fitted["speed_per_write"]) - prior["speed_per_write"])
            < 1e-7
        )
    assert result["two_paths_to_last"] < 1e-12
    for change in result["changes"].values():
        assert change["time_orientation"] > 0.999999
        assert change["preserves_pairing"] < 3.1e-7
        assert change["max_position_error"] < 1.2e-7
        assert change["max_velocity_error"] < 1.7e-8
        assert change["max_bearing_error"] < 6e-7
    assert result["changes"]["0 to 3"]["without_map"] > 0.23


def test_interval_certificate_from_timing_only():
    from . import signal_radius as check

    receipt = json.loads((HERE / "signal_radius.json").read_bytes())
    assert receipt["source_sha256"] == digest(sr.SOURCE)
    assert receipt["risk"] < 5.2e-11
    meta, cal, (early,) = sr.load()
    tapes = np.array(receipt["counts"])
    assert tapes.shape == (171, 7, 7)
    assert np.all(tapes >= 0) and (tapes.sum(axis=(-2, -1)) == check.N).all()
    names = meta["panels"][0]
    ids = [names.index(n) for n in check.NAMES]
    theory = np.stack([early[0, ids[i], ids[j]] for i, j in check.ENTRIES])
    assert np.max(abs(tapes / check.N - theory)) < 1.1e-6
    for end in range(2):
        out = check.infer(cal, tapes, end)
        assert out == receipt["clocks"][end]
        assert out["one_stop"]["weighted_norm_upper"] < 0.851
        assert out["one_stop"]["all_invertible_certified"]
        assert out["mixed"]["weighted_norm_upper"] < 0.567
        assert out["initial"]["determinant"][0] < 0 < out["initial"]["determinant"][1]
        assert out["steps"][1][0] > out["steps"][3][1]
        assert out["initial_to_last"][0] < 0.53928 < out["initial_to_last"][1]
        assert len(out["unresolved"]) in (24, 32)
    # The bounds on cosh use an exact nonnegative rational remainder.
    for d in [F(0), F(1, 7), F(4), F(5)]:
        approx = check.argument(d)
        exact = np.cosh(float(d))
        assert float(approx.lo) - 1e-11 <= exact <= float(approx.hi) + 1e-11


def test_matching_preparations_matters():
    # A label mismatch on only one arm can be invisible in all one-arm
    # timing measurements. Here a phase reversal changes the joint trial.
    chart, _, _ = guide()
    _, cal, _ = sr.load()
    x, y = [src.taps(group)["8.7"] for group in chart["arms"]]
    turn = np.diag([1, 1, -1])
    m, n = 1 - x[0, 0].real, 1 - y[0, 0].real

    def trial(b):
        pair = m * n
        same = np.trace(x[1:, 1:] @ b[1:, 1:]).real
        return sr.joint(
            np.array([(1 - m) * (1 - n), m * (1 - n), (1 - m) * n, same, pair - same]),
            cal,
        )

    actual = trial(y)
    rotated = trial(turn @ y @ turn)
    assert abs(np.trace(y[1:, 1:]) - np.trace((turn @ y @ turn)[1:, 1:])) < 1e-15
    assert report.error(actual - rotated) > 1e-4
    for end in (0, 1):
        delta = sr.local(actual - rotated, end)
        assert abs(delta[0]) < 1e-14
        assert abs(delta[1 + end]) > 1e-6


def test_entire_diameter_and_one_reference_control():
    from . import arrival_source
    from . import signal_depth as depth

    m, cal, (early,) = sr.load()
    chart, _, _ = guide()
    rational = np.vectorize(F, otypes=[object])(cal)
    # Check all seven fractions by generating the two alternatives
    # through the independent EF and AB releases. Unseen input labels
    # are averaged before testing either timing equation.
    for path, ranks in chart["arms"]:
        plant = src.sector(path, ranks, [1] * 7)
        first, second = [arrival_source.at_source(plant, i, 3, path) for i in (4, 0)]
        for h in range(-3, 4):
            mult = F(4) ** h
            w = mult / (1 + mult)
            terminal = np.zeros((2, 2), complex)
            for launch, f in ((first, float(w)), (second, 0.5)):
                waves, prob = arrival_source.mixture(launch, (f, 0, 1))
                for p, v in zip(prob, waves, strict=True):
                    tap = v[3, [3, 5]]
                    terminal += p * tap.T @ tap.conj() / 4
            p = terminal.trace().real
            assert abs(p - 3 / 32) < 1e-13
            v = terminal / p
            assert abs(v[0, 0] - v[1, 1] - float(w)) < 1e-12
            assert abs(2 * v[0, 1] - float(1 - w)) < 1e-12
            assert abs(depth.depth(w) - h * np.log(2)) < 1e-14
            for f in (F(1, 2), F(4, 5), w):
                u = depth.coefficient(f, w)
                c = u / np.sqrt(
                    float(depth.coefficient(f, f) * depth.coefficient(w, w))
                )
                assert abs(c - np.cosh(depth.depth(f) - depth.depth(w))) < 1e-12
                if f == depth.HALF:
                    assert np.array_equal(
                        depth.prediction(rational, f, w),
                        depth.prediction(rational, f, f),
                    )
    obs = depth.run()
    saved = json.loads((HERE / "signal_depth.json").read_bytes())
    assert saved["calculated_diameter"] == obs["calculated_diameter"]
    assert saved["first_sha256"] == digest(sr.SOURCE)
    assert obs["balanced_vs_six"]["self_trial_change"] > 2.4e-5
    assert obs["balanced_vs_six"]["filtered_fixed_reference_change"] > 0.0094
    n = m["panels"][0].index("0.3")
    for rec in obs["inference"]:
        assert rec["max_joint_error"] < 4.1e-13
        assert rec["max_success_error"] < 3e-13
        assert rec["max_cosh_error"] < 3.1e-8
        assert abs(rec["zero_to_six_cosh"] - 1.25) < 2.1e-8
        expect = [3 / 32, 3 / 32] if rec["bank"] == 0 else [21 / 512, 39 / 1280]
        assert report.error(np.array(rec["success"])[[0, 12]] - expect) < 1e-10
        # Erasing every other bin and all cross-pair first readings
        # must leave the reduced inference intact.
        end = rec["end"]
        data = sr.local(early[rec["bank"], n:, n:], end)
        only = np.full(data.shape, np.nan)
        only[..., depth.TIMES[end]] = data[..., depth.TIMES[end]]
        np.fill_diagonal(only[..., 0], 0)
        j = np.arange(len(data))
        only[j, j, 0] = data[j, j, 0]
        absolute, u = depth.one_step(cal, only, end)
        assert abs(absolute - rec["success"]).max() < 6e-11
        assert np.isfinite(u).all()
