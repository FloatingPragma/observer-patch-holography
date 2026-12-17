"""Independent return calculation using permutation paths and Gaussian moments."""

import json
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import comb, factorial

import numpy as np
import pytest
from flint import acb, arb, ctx

from . import beam_paths as b

DATA = json.loads(b.RAW.read_bytes())
CHART = json.loads((b.HERE / "phase_chart.json").read_bytes())
SRC = b.HERE.parents[1] / "openwave" / "row_26" / "matched_sources.json"


def rational(x):
    q = F(str(x))
    return arb(q.numerator) / q.denominator


def histories():
    # Independent word expansion. The vacancy sits in I,G,H,V order.
    g = arb.pi() / 4
    d = arb(1) / 216
    omega = (g * g + d * d).sqrt()
    i = acb(0, 1)
    s = (-i * (g + d)).exp()
    a = s * (omega.cos() + i * d * omega.sin() / omega)
    c = s * (omega.cos() - i * d * omega.sin() / omega)
    t = i * s * g * omega.sin() / omega
    z = (-i * (2 * d)).exp()
    paths = {(3, "012"): acb(1)}
    out = []
    for edge in [0, 1, 2, 0, 1, 2, 0, 1]:
        after = defaultdict(acb)
        for (v, seq), amp in paths.items():
            if v in (edge, edge + 1):
                q = amp * z ** (2 - edge)
                after[v, seq] += q * (c if v == edge else a)
                after[2 * edge + 1 - v, seq] += q * t
            else:
                j = edge - int(v < edge)
                flip = seq[:j] + seq[j : j + 2][::-1] + seq[j + 2 :]
                q = amp * z ** (3 - v) / (1 + i)
                after[v, seq] += q
                after[v, flip] += q * i
        paths = after
        out.append(
            [{w: a for (y, w), a in paths.items() if y == k} for k in [3, 2, 1, 0]]
        )
    return out[-2:]


def contraction(left, right, z):
    trace = [1, None, arb(1) / 3, arb(1) / 9 - 2 * z]
    return sum(
        u * v.conjugate() * trace[sum(x != y for x, y in zip(p, q, strict=True))]
        for p, u in left.items()
        for q, v in right.items()
    )


def moments(delta, coherence):
    # d = 1/216 - y/108 where y has variance 18.
    # Use exact Gaussian moments instead of the quadrature nodes.
    g = arb.pi() / 4
    mu = arb(1) / 216
    var = arb(18) / 108**2
    m = [arb(1), mu]
    terms = 20
    for j in range(2, 2 * terms + 3):
        m.append(mu * m[-1] + var * (j - 1) * m[-2])
    q = arb(0)
    integral = arb(0)
    for n in range(terms + 1):
        r, s, t = [
            sum(comb(n, i) * g ** (2 * n - 2 * i) * m[2 * i + j] for i in range(n + 1))
            for j in range(3)
        ]
        c = arb((-4) ** n) / factorial(2 * n + 1)
        a = c / (n + 1)
        if n == terms:
            bound = abs(c) * 2 * g * r * abs(coherence.imag) + abs(a) * (
                abs(delta) * g * g * r + g * (r + t) * abs(coherence.real)
            )
            assert bound < arb("1e-35")
            tail = arb(0, "1e-35")
            return q + tail, integral + tail
        sine = c * 2 * g * r * coherence.imag
        cosine = a * (delta * g * g * r + 2 * g * s * coherence.real)
        q += sine + cosine
        integral += sine / (2 * n + 2) + cosine / (2 * n + 3)
    raise AssertionError


def responses(mode):
    # Backward propagation on faces. No link evolution or numerical S matrix.
    support = CHART["support"]
    areas = [F(x) for x in support["areas"]]
    if mode == "scale":
        areas = [a * F(33, 32) for a in areas]
    if mode == "shape":
        areas[4] *= F(3, 4)
        areas[6] *= F(5, 4)
    count = len(areas)
    links = support["field"]
    rows = {}
    L = np.zeros((count, count), int)
    for i, _, j, _, u, v in links:
        rows[i, j] = u, v
        rows[j, i] = v, u
        L[u, u] += 1
        if v >= 0:
            L[v, v] += 1
            L[u, v] -= 1
            L[v, u] -= 1
    n = DATA["holders"]

    def edge(k):
        return rows[tuple(n[c] for c in k)]

    assert [edge(k) for k in ["GI", "VH", "WP", "GH"]] == [
        (1, 6),
        (1, 4),
        (0, 2),
        (6, 1),
    ]
    assert [edge(k) for k in DATA["receivers"]] == [
        (1, 2),
        (2, 4),
        (3, 0),
        (2, 5),
        (0, 1),
        (1, 4),
        (6, 0),
        (6, 4),
        (6, 1),
        (1, 6),
    ]
    assert L[0, 6] == -2
    guards = [
        rows[j, sink]
        for sink in DATA["guards"]
        for j in CHART["ports"][str(sink)][1:]
        if (j, sink) in rows
    ]
    starts = [(v, u) for u, v in guards]
    columns = [
        starts,
        starts + [(4, 1)],
        starts + [(4, 1), (6, 1)],
        starts + [(4, 1), (6, 1), (6, 1)],
    ]
    columns.extend([[(1, 6)], [(1, 4)], [(0, 2)]])
    out = []
    for k in DATA["receivers"]:
        u, v = edge(k)
        start = [F(int(i == u) - int(i == v), 9) / a for i, a in enumerate(areas)]
        previous = [F(0)] * count
        w = start
        series = []
        for j in range(3):
            assert all(not x for x in w[support["upto"][j + 1] :])
            series.append([sum((w[i] - w[t] for i, t in x), F(0)) for x in columns])
            if j == 2:
                break
            y = defaultdict(F)
            for i, t in enumerate(w):
                if t:
                    for f in np.flatnonzero(L[i]):
                        y[f] += t * int(L[i, f])
            previous, w = (
                w,
                [
                    2 * a - b - y[i] / (9 * areas[i])
                    for i, (a, b) in enumerate(zip(w, previous, strict=True))
                ],
            )
        out.append(series)
    return out


def check(key, rec, paths, transfers):
    src = json.loads(SRC.read_bytes())
    h = rational(src["trials"]["GHI_only"]["high_minus_low"]["switch"][0]) / 2
    z = {"selected": arb(1) / 18, "remaining": -arb(1) / 9, "high": h, "low": -h}.get(
        key, arb(0)
    )
    if key.endswith(("+", "-")):
        z = arb(1) / 18 if key[-1] == "+" else -arb(1) / 9
    before, after = paths
    p = [contraction(u, u, z).real for u in before]
    cross = contraction(before[1], before[2], z)
    if key.startswith("read"):
        cross = acb(0)
    if key.startswith("stopped"):
        q = j = contraction(after[1], after[1], z).real - p[1]
    else:
        q, j = moments(p[2] - p[1], cross)

    def close(actual, target):
        assert abs(actual - rational(target)) < arb("6e-13"), (key, actual, target)

    close(p[1], rec["H_before"])
    close(p[1] + q, rec["H_after"])
    for k, receiver in enumerate(transfers):
        off, gain = arb(0), arb(1)
        if key == "gains":
            off = arb([24, -4, 17, -15, 6, -12, 11, 14, -13, -15][k]) / 100
            gain = arb([13, 19, 17, 10, 14, 13, 22, 18, 9, 11][k]) / 16
        held = off + gain * [0, 0, 0, 0, 1, 1 - p[0], 0, 1, -p[2] - p[3], p[3]][k]
        final = arb(int(k == 8))
        for t, panel in enumerate(receiver):
            y = [rational(x) for x in panel]
            held += gain * sum(w * f for w, f in zip(p, y[:4], strict=True))
            active = held + gain * (j * y[4] + q * final)
            final += y[4]
            close(held, rec["held"][k][t])
            close(active, rec["released"][k][t])
            for index, name in enumerate(["GI", "VH", "WP"]):
                amp = rational([1.1, 0.8, 1.2][index]) if key == "gains" else arb(1)
                for i, sign in enumerate([-1, 1]):
                    close(
                        active + sign * gain * amp * y[index + 4],
                        rec["pulses"][name][i][k][t],
                    )


def test_all_returns():
    for k, pin in DATA["inputs"].items():
        path = SRC if k == "matched_sources" else b.HERE / (k + ".json")
        assert sha256(path.read_bytes()).hexdigest() == pin
        assert (
            json.loads(path.read_bytes())["manifest_sha256"] == DATA["manifest_sha256"]
        )
    with ctx.workprec(192):
        paths = histories()
        bank = {k: responses(k) for k in ["normal", "shape", "scale"]}
        for key, rec in DATA["trials"].items():
            check(key, rec, paths, bank.get(key, bank["normal"]))


def test_face_support_and_clock():
    from ...openwave.row_27 import fork_light

    read = fork_light.cached(CHART["ports"])
    faces = {
        frozenset(fork_light.cells(read, (DATA["holders"][k], port)))
        for k in "GHI"
        for port in read(DATA["holders"][k])
    }
    assert sorted(len(f) for f in faces) == [6, 12, 96]
    results = b.make()
    clock = results["transferred_P_clock"]
    pair = clock["clock"]
    assert pair == [1549354378, 1549354425]
    assert any((pair[0], 1) in f and (pair[1], 2) in f for f in faces)
    assert clock["step_if_kappa_18"][0] < 1 / 3 < clock["step_if_kappa_18"][1]
    for key in ("selected", "remaining"):
        x, y = clock["sums_if_kappa_18"][key]
        assert x < 19 < y and y - x < 0.012


def test_native_only():
    # The four ratios do not require any phase pulse, GH observation,
    # H vacancy count, later sample or independent timing calibration.
    for key in ["stopped+", "stopped-"]:
        rec = DATA["trials"][key]
        four = [
            [
                b.ball(F(str(x)) - F(str(y)), 2 * b.EPS)
                for x, y in zip(on[:2], off[:2], strict=True)
            ]
            for on, off in zip(rec["released"][4:8], rec["held"][4:8], strict=True)
        ]
        result, _, _ = b.unpulsed(four)
        for measured, value in zip(result, [9, 18, 144], strict=True):
            assert measured.lo < value < measured.hi


def test_existing_records():
    # Verify the stopped A,C entries from the exact two-shear coefficients.
    # C is adjacent to faces 14 and 4 and A to faces 6 and 0.
    x, y, u, v = F(1, 9), F(1, 18), F(1, 144), F(1, 9)
    d = (v - 3 * u) * x + u * y
    e = 3 * u - u * (3 * x + 40 * u) + v * (x - 2 * u)
    expected = [(0, 0), (0, d), (u, d + e), (2 * u, d + 2 * e)]
    doc = json.loads((b.HERE / "beam_parity.json").read_bytes())
    result = b.archived(DATA)
    for name, trial in result["trials"].items():
        A, C = [sorted(doc["receivers"][k]["records"][name][7]) for k in "AC"]
        for i, row in enumerate(A):
            assert row[:2] == [round(a * 10**6) for a in expected[i]]
        assert [a[0] for a in C] == [round(-y * 10**6)] * 3 + [0]
        lo, hi = trial["sum_at_supplied_step"]
        assert 18.994 < lo < 19 < hi < 19.007
        for n, (x0, x1) in zip(
            [9, 18, 144], trial["areas_per_step_squared"], strict=True
        ):
            assert x0 < n < x1


def test_controls():
    data = b.make()
    assert json.loads((b.HERE / "beam_paths.json").read_bytes()) == data
    rows = data["trials"]

    def encloses(r, x):
        assert r[0] <= x <= r[1]

    for k, r in rows.items():
        target = {"scale": 19 * 33 / 32, "shape": 22.5}.get(k, 19)
        encloses(r["sum_at_supplied_step"], target)
        encloses(r["without_pulses"]["sum_at_supplied_step"], target)
        encloses(r["calibrated_W_over_T"], -0.9 if k == "shape" else -0.875)
        if k.startswith("stopped"):
            encloses(r["P_profile"], 1)
            encloses(r["stopped_four_sum_at_supplied_step"], 19)
    assert rows["read+"] == rows["read-"]
    assert (
        rows["scale"]["sum_at_supplied_step"][0]
        > rows["blank"]["sum_at_supplied_step"][1]
    )
    assert (
        rows["shape"]["calibrated_W_over_T"][1]
        < rows["blank"]["calibrated_W_over_T"][0]
    )


def test_degenerate_and_changed_late_report():
    rec = json.loads(json.dumps(DATA["trials"]["selected"]))
    rec["released"][2][2] += 0.00001
    with pytest.raises(AssertionError):
        b.inference(rec)
    rec["pulses"]["WP"][1] = rec["pulses"]["WP"][0]
    with pytest.raises(ValueError, match="consistent with zero"):
        b.inference(rec)
