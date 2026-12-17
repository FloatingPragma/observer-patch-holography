"""Check the unrounded result by fitting the two raw banks independently."""

import json
from fractions import Fraction

import numpy as np
import pytest

from . import loop_dimension as measurement


def read(name):
    return json.loads((measurement.BASE / (name + ".json")).read_bytes())


def bank(source):
    out = {}
    for pair, counts in source.items():
        matrix = np.array(counts)
        out[pair] = (matrix @ [1, -1, 0]) / matrix.sum(axis=1)
        out[pair[::-1]] = -out[pair]
    return out


def test_raw_frame_and_holdout():
    result = measurement.run()
    assert result == read("loop_dimension")
    trees, circuits = (
        read("split_ports")["reports"],
        read("loop_pulses")["signed_filters"],
    )
    h, k = bank(trees["BDHI"]), bank(trees["ACEFG"])
    shared = ["DG", "GH", "GI"]
    a, b = (np.array([t[e] for e in shared]).T for t in (h, k))
    diffs = np.abs(a[:, None] - b[None, :]).max(axis=2)
    assert np.max(np.abs(a - b)) > 0.89
    # A single signed mean must lie in both .005 intervals.
    assert np.all((diffs <= 2 * 0.005).sum(axis=1) == 1)
    assert np.all((diffs <= 2 * 0.005).sum(axis=0) == 1)
    order = np.argmin(diffs, axis=1)
    assert list(order) == result["K_filters_in_H_order"]
    # Fit all contacts at once to the raw templates chosen by H.
    # Do not use the fitted axes or the pulse reader's angular coordinates.
    for group, slot, perm in [
        ("BDHI", "HPI", np.arange(12)),
        ("ACEFG", "GJK", order),
    ]:
        step = {}
        for reports in (trees[group], circuits[slot]):
            observed = bank(reports)
            target = np.array([v[perm] for v in observed.values()]).T
            weights = np.linalg.lstsq(a, target, rcond=None)[0]
            coeff = np.rint(weights).astype(int)
            assert np.all(np.abs(coeff).sum(axis=0) == 1)
            assert np.abs(a @ coeff - target).max() < 0.00155
            for edge, column in zip(observed, coeff.T, strict=True):
                assert step.setdefault(edge, tuple(column)) == tuple(column)
        assert len(step) == 24
        path = ["GH", "HJ", "JP", "PK", "KI", "IG"]
        assert np.array_equal(sum(np.array(step[e]) for e in path), [0, 0, 0])
        assert np.linalg.matrix_rank(np.array(list(step.values()))) == 3
    assert result["signed_mean_sampling_bound"] < 1.15e-20


def test_direct_raw_motion():
    trees, pulses, plan = (
        read("split_ports"),
        read("loop_pulses"),
        read("loop_forecast"),
    )
    result = read("loop_dimension")
    for listener, side, ring in [("H", "BDHI", "HPI"), ("K", "ACEFG", "GJK")]:
        table = bank(trees["reports"][side])
        # Reconstruct changes by differencing the pinned site probabilities.
        p = np.array(plan["predictions"][listener]["sites"][0]) / plan["scale"]
        change = np.diff(p[3:7], axis=0)
        raw = (
            np.array(
                [
                    change[0, 6] * table["DG"],
                    change[1, 7] * table["GH"],
                    change[2, 8] * table["GI"] + change[2, 2] * table["BC"],
                ]
            )
            / 2
        )
        assert np.linalg.svd(raw, compute_uv=False)[-1] > 0.053
        collapsed = raw.copy()
        collapsed[2] = raw[1]
        assert np.linalg.matrix_rank(collapsed) == 2
        stop = result["active"][listener]
        numerator = np.rint(collapsed * 2**23 * 10**5).astype(np.int64)
        assert min(measurement.margins(numerator.tolist())) < 0
        assert Fraction(stop["squared_error_bound"]) < Fraction(1, 10000)
        circuit = bank(pulses["signed_filters"][ring])
        for short, long in (("GH", "GIK"), ("IK", "IGH")):
            near = np.linalg.norm(circuit[short]) / 2
            far = np.linalg.norm(circuit[long[:2]] + circuit[long[1:]]) / 2
            assert 3 * (far - 0.0174) > 5 * (near + 0.0087)


def test_unmatched_records_fail():
    source = read("split_ports")["reports"]
    a = measurement.signed(source["BDHI"])
    b = measurement.signed(source["ACEFG"])
    for key in ["DG", "GH", "GI"]:
        b[key][0] = b[key][1]
    with pytest.raises(AssertionError):
        measurement.correspondence(a, b)


def test_agreement_without_spatial_coordinates():
    """Compare all twelve entries, once by paths and once by local changes."""
    trees = read("split_ports")["reports"]
    plan = read("loop_forecast")
    order = read("loop_dimension")["K_filters_in_H_order"]
    layers = read("end_map")["layers"]
    series = []
    for observer, side in [("H", "BDHI"), ("K", "ACEFG")]:
        d = bank(trees[side])
        path = {"C": np.zeros(12)}
        for edge in ["CB", "BA", "CD", "DE", "BF", "DG", "GH", "GI"]:
            path[edge[1]] = path[edge[0]] + d[edge] / 2
        steps = np.array([path[x] for x in plan["names"]])
        trial = plan["predictions"][observer]
        sites = np.array(trial["sites"]) / plan["scale"]
        net = np.array(trial["net_current"]) / plan["scale"]
        means = sites @ steps
        currents = np.zeros_like(means[:, 1:])
        index = 0
        for t in range(30):
            for contact in layers[t % 5]:
                currents[:, t] += net[:, index, None] * d[contact] / 2
                index += 1
        assert index == net.shape[1] == 48
        assert np.abs(np.diff(means, axis=1) - currents).max() < 0.000015
        series.append([steps, means, currents])
    for (h, k), limit, wrong in zip(
        zip(*series, strict=True),
        [0.000675, 0.000626, 0.000308],
        [0.44, 0.44, 0.16],
        strict=True,
    ):
        assert np.max(abs(h - k[..., order])) < limit
        assert np.max(abs(h - k)) > wrong
