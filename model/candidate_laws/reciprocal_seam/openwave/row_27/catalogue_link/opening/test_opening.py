"""Source support, gradient controls and signed pilots."""

import json
from fractions import Fraction as Q

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.opening import (
    read as a,
)


def rows():
    return json.loads((a.HERE / "readings.json").read_bytes())["cases"]


def test_prices_and_timing():
    assert a.r.m.matches(a.HERE / "readings.json", a.run())
    for d in rows():
        assert d["magnetic"][:2] == [["0", "0"]] * 2
        assert d["clock_cosine_over_blank"] < d["separate_reference_cosine_change"] < 0
        assert d["common_midpoint_cosine_change"] == d["no_lead_cosine_change"] == 0
        for position in d["passive"]:
            assert position["offset"] < 0
            assert position["visibility_ratio"] < 1
            assert abs(position["signed_pilot_phase"] - d["pilot_phase"]) < 1e-16
        lo, *middle, hi = d["mean_changes"]
        assert Q(lo[1]) < 0 < Q(hi[0])
        if d["faces"][0] == 77348:
            assert middle == [["0", "0"]]
        for case in d["readings"]:
            assert case["forward"]["write_change"] < 0 < case["inverse"]["write_change"]
            assert case["forward"]["display_turn"] * case["inverse"]["display_turn"] < 0
            assert abs(case["source_only_current"]) > 1e5 * abs(
                case["forward"]["write_change"]
            )


def test_unknown_faces():
    # Two algebraic continuations of the local chart, same first three turns.
    pairs, patches, _ = a.r.m.source_data()
    for d in rows():
        (p,) = [
            p for pair, p in zip(pairs, patches, strict=True) if pair[:2] == d["faces"]
        ]
        missing = np.flatnonzero(np.array(p["right"]) < 0)
        C = a.r.incidence(p)
        src = next(i for i, z in enumerate(p["taps"]) if z[:6] == d["source_tap"])
        idx = [p["ids"].index(d[k]) for k in ("pilot", "meter")]
        for join in (False, True):
            add = np.zeros((len(C), 1 if join else len(missing)))
            add[missing, 0 if join else np.arange(len(missing))] = -1
            full = np.column_stack((C, add))
            weight = np.r_[np.array(p["corners"]) / 6, np.ones(add.shape[1])]
            gram = (full.T @ full) / weight[:, None]
            v = -full[src] / weight
            before = np.zeros_like(v)
            for line in d["magnetic"]:
                np.testing.assert_allclose(
                    v[idx], list(map(float, map(Q, line))), atol=1e-15
                )
                before, v = v, 2 * v - before - gram @ v / 9


@pytest.mark.collider
def test_source_offset_and_signed_gain():
    gate = pytest.importorskip(
        "science.gateway_clock.gateway", reason="Requires adjacent Collider"
    )
    h = a.r.H
    x, w = gate.quadrature(40)
    for d in rows():
        theta = 2 * d["passive"][1]["offset"]
        phi = d["pilot_phase"]
        for case in d["readings"]:
            noise = x * np.sqrt(-2 * np.log(case["visibility"]))
            for flip, label in [(0, "forward"), (1, "inverse")]:

                def measure(source, pilot):
                    u = noise + source + pilot
                    red, _ = gate.exits(u, 1, flip * np.pi - h)
                    blue, db = gate.exits(u, 1, flip * np.pi + h)
                    z = (red.conj() * blue).sum(axis=-1) @ w
                    j = (3j * (blue.conj() * db).sum(axis=-1) @ w).real
                    return z, j

                def excess(pilot):
                    return (measure(theta, pilot)[1] - measure(0, pilot)[1]) / 2

                y0 = measure(0, 0)[0]
                y1 = (y0 + measure(theta, 0)[0]) / 2
                got = case[label]
                assert abs(np.angle(y1 / y0) - got["phase_change"]) < 1e-15
                assert (
                    abs((excess(phi) - excess(-phi)) / 2 - got["write_change"]) < 1e-15
                )
                assert (
                    abs(excess(0) - (-1) ** flip * case["source_only_current"]) < 1e-15
                )
                mid = measure(theta / 2, 0)[0] - measure(-theta / 2, 0)[0]
                assert abs(mid) < 1e-15


def test_local_phases_fix_source_magnitude():
    phases = json.loads((a.price.HERE / "phases.json").read_bytes())
    receipt = json.loads((a.HERE / "readings.json").read_bytes())
    assert phases["price_sha256"] == receipt["source_sha256"]
    for d, panel in zip(receipt["cases"], phases["cases"], strict=True):
        assert d["faces"] == panel["faces"]
        for trial in panel["trials"]:
            for line in trial["by_gain_endpoint"]:
                first, second, _ = map(Q, line)
                scale2 = 108 * (second - 2 * first) / Q(panel["K"])
                assert scale2 == 1
                response2 = scale2 * Q(d["magnetic"][2][1]) ** 2
                assert (
                    abs(float(response2) - (12 * d["passive"][1]["offset"]) ** 2)
                    < 1e-17
                )
