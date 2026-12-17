"""Check time transfer, independent wave profiles and held terminal signs."""

import json
from copy import deepcopy
from itertools import pairwise
from math import atanh, hypot, pi, sin

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from . import clock_triangle as c
from . import joint_audit, wave_source
from . import joint_plan as jp


def read(path):
    return json.loads(path.read_bytes())


RAW = read(c.INPUT)
OUT = read(c.HERE / "clock_triangle.json")


def test_reproduce():
    assert OUT == c.make()
    assert OUT["audit"]["sampling_bound"] < 1.1e-12
    assert (
        OUT["support"]
        == "1915765265cbfa72a7f72335c40ed8d6e82d2fa953276f256d2bf4e62d9a2310"
    )


def test_local_clocks():
    chart = read(c.HERE / "phase_chart.json")
    lookup = wave_source.fork.cached(chart["ports"])
    g = pi / 4
    chi = 1 / 108
    freq = hypot(g, chi / 2)
    p1 = (g * sin(freq) / freq) ** 2
    for h, standard in RAW["standards"].items():
        a, b = standard["pair"]
        (p,) = [p for p, row in lookup(a).items() if row == (b, True)]
        assert (b, wave_source.fork.OTHER[p]) in wave_source.fork.cells(lookup, (a, p))
        route = RAW["clock_paths"][h]
        assert route[0] == a and route[-1] == RAW["names"][h]
        assert all((y, True) in lookup(x).values() for x, y in pairwise(route))
        for key, val in {
            "active": freq / atanh(chi / (2 * freq)),
            "idle": chi / (2 * atanh(1 - p1)),
            "step": chi,
        }.items():
            lo, hi = OUT["calibration"][h][key]
            assert lo <= val <= hi
        assert abs(standard["active"][0] / c.STOCK - p1) < c.ERROR
    assert c.crossing_choices(RAW, RAW["standards"]["W"]["active"][3]) == [4, 8]


def test_blind_two_way():
    blank = deepcopy(RAW)
    opening = blank.pop("open_after")
    for rows in blank["links"].values():
        rows.reverse()
        for trial in rows:
            trial["records"].reverse()
    meters = c.calibrations(blank)
    data = c.scans(blank, meters)
    reg = c.Registration(meters, {k: v for k, v in data.items() if "P" in k})
    assert reg.report() == OUT["relative"]
    p, q = opening["P"]
    for h in "WT":
        k, n = opening[h]
        lo, hi = reg.report()[h]["phase_offset"]
        assert lo < (n - q) / 108 - (k - p) * pi / 6 < hi < 0
        for key in ["phase_slope", "delay_in_local_ticks", "delay_in_p_ticks"]:
            lo, hi = reg.report()[h][key]
            assert 0.9994 < lo <= 1 <= hi < 1.0006
    held = c.closure(data, reg)
    assert held["WT"]["samples"] + held["TW"]["samples"] == 15
    assert sum(e["samples"] for e in held.values()) == 44
    assert max(e["max_tick_error"] for e in held.values()) < 0.00335
    packets = c.reciprocity(reg, data)
    assert all(
        x["minimum"] > 0.0734 and x["band_error"] < 0.0181 for x in packets.values()
    )
    assert abs(packets["WT"]["phase_residual_at_three"]) < 0.000023
    assert packets["WT"]["one_later_phase"] < -2.99
    for r in blank["links"]["WT"][0]["records"]:
        r["send"] = r["quiet"]
    with pytest.raises(ValueError, match="unresolved"):
        c.scans(blank, meters)


def test_clockwise_and_reverse_without_origins():
    loops = OUT["offset_free"]
    lo, hi = loops["circulation"]
    assert -0.00235 < lo <= 0 <= hi < 0.00235
    lo, hi = loops["receive_WT_one_later"]
    assert 0.9973 < lo <= 1 <= hi < 1.0027
    for arm in loops["arms"].values():
        lo, hi = arm["half_round_trip"]
        assert 0.99956 < lo <= 1 <= hi < 1.00044
    for h in "PW":
        ratios = [
            loops["arms"][key]["homes"][h]["range_per_first_delay"]
            for key in ("PW", "WT", "PT")
        ]
        assert all(a[1] < b[0] for a, b in pairwise(ratios))


def test_readout_rejects_reversed_signal_and_skipped_mark():
    cal = c.calibrations(RAW)
    entry = max(RAW["links"]["WT"], key=lambda row: len(row["records"]))
    reversed_sign = deepcopy(entry)
    for row in reversed_sign["records"]:
        row["send"], row["quiet"] = row["quiet"], row["send"]
    with pytest.raises(ValueError, match="opposite"):
        c.hear(cal["T"], [reversed_sign])
    skipped = deepcopy(entry)
    # Drop an interior mark in the receiver's own phase order.
    rows = skipped["records"]
    rows.sort(key=lambda row: c.centre(c.difference(row["mark"], cal["T"]["origin"])))
    rows.pop(1)
    with pytest.raises(ValueError, match="gap"):
        c.hear(cal["T"], [skipped])


def test_reciprocal_kernel():
    cfg = read(c.HERE / "phase_chart.json")["support"]
    faces = cfg["areas"]
    ne = len(cfg["field"])
    curl = np.zeros((ne, len(faces)), int)
    labels = {}
    sink = RAW["new_guard"][0]
    delta = np.zeros(ne, int)
    for j, (a, _, b, _, x, y) in enumerate(cfg["field"]):
        labels[a, b] = (j, 1)
        labels[b, a] = (j, -1)
        delta[j] = (a == sink) - (b == sink)
        curl[j, x] += 1
        if y >= 0:
            curl[j, y] -= 1
    assert sum(abs(delta)) == 3 and not np.any(curl.T @ delta)
    pick = np.zeros((3, ne))
    for i, (a, b) in enumerate(["PW", "WY", "TX"]):
        j, s = labels[RAW["names"][a], RAW["names"][b]]
        pick[i, j] = s
    assert not np.any(pick @ delta)
    C = csr_matrix(curl)

    def apply(y):
        return C @ ((C.T @ y) / np.array(faces)[:, None]) / 9

    old = np.zeros((ne, 3))
    new = apply(pick.T)
    kernels = []
    outgoing = RAW["calibration"]["outgoing"]
    for _ in range(5):
        m = pick @ new
        assert np.max(abs(m - m.T)) < 1e-14
        for (a, b), row in outgoing.items():
            j, s = labels[RAW["names"][a], RAW["names"][b]]
            quiet, signal = row[len(kernels)]
            assert (
                abs(jp.detector(signal) - jp.detector(quiet) - s * new[j, 2])
                < c.FIELD_ERROR
            )
        kernels.append(m)
        old, new = new, 2 * new - apply(new) - old
    for (a, b), records in c.scans(RAW, c.calibrations(RAW)).items():
        i, j = "PWT".index(a), "PWT".index(b)
        assert kernels[0][i, j] == 1 / 9
        for _, samples in records:
            for k, (_, v) in enumerate(samples):
                assert abs(kernels[k][j, i] - v) < c.FIELD_ERROR


def test_held_marginals():
    assert joint_audit.bound() <= c.INTEGRATION_ERROR
    survey = joint_audit.survey()
    graph, edges, modes, means, shifts = survey
    u, v = edges.index("PW"), edges.index("XT")
    frame, names = read(jp.PRIOR), read(jp.NAMES)
    orders = {
        jp.key(o): o
        for o in jp.order(frame["receivers"]["A"], names["opened"]["A"]["names"])
    }
    selected = read(c.SCORE)["homes"]["P"]["check"]["picked"]
    assert selected == "344"
    order = [[x for x, j in orders[selected].items() if j == n] for n in range(1, 6)]
    for tag, trial in RAW["held_out"].items():
        start, end = tag
        delta = shifts[end] - shifts[start]
        # Reuse the independent forward ordered-product integral with
        # its first terminal tap replaced by TX. Keep all drives fixed.
        other = modes.copy()
        other[-1, u] = -modes[-1, v]
        base = deepcopy(means)
        base[start][-1, u] = -means[start][-1, v] - delta[v] - delta[u]
        aux = (graph, edges, other, base, shifts)
        pw, limits_pw = joint_audit.integral(survey, tag, order)
        assert all(
            v <= u for v, u in zip(limits_pw, (1.5, 1.25, 2, 0.1, 4), strict=True)
        )
        tx, limits = joint_audit.integral(aux, tag, order)
        assert all(v <= u for v, u in zip(limits, (1.5, 1.25, 2, 0.1, 4), strict=True))
        for h, bins, j in [("P", pw, 2), ("W", pw, 3), ("T", tx, 2)]:
            p = bins[:, 1] + bins[:, j]
            expected = np.array([bins[:, 0], p, 1 - bins[:, 0] - p]).T
            assert (
                np.max(abs(expected - np.array(trial["terminal"][h]) / c.STOCK))
                < c.ERROR
            )
        report = OUT["passages"][tag]
        assert report["compatible_durations"] == report["W_active_compatible"] == [5]
        assert report["phase_cost"] < 0.00890
        assert report["residual_with_errors"] < 0.000541
        candidates = report["orders"]
        assert candidates["344"] == candidates["345"]
        if tag == "PT":
            assert abs(candidates["354"] - report["terminal"]["T"]["reading"]) > 0.24
        else:
            assert len(set(candidates.values())) == 1
