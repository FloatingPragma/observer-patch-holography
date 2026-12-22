"""Cross-check the rate witness on the ordinary L3-1663001 delivery."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from flint import arb, ctx
from scipy.linalg import expm

from ...chime import memory, ports
from ...unison_spindle import law as spindle
from ...unison_weave import law as weave
from . import retime

HERE = Path(__file__).parent
SAVED = json.loads((HERE / "retime.json").read_bytes())
X = [Q(n, SAVED["denominator"]) for n in SAVED["center_numerators"]]
RADIUS = Q(SAVED["one_norm_radius"])


def test_receipt_and_radius():
    assert json.loads(json.dumps(retime.certificate())) == SAVED
    assert (
        SAVED["opening_sha256"]
        == sha256((HERE / "rate_openings.npz").read_bytes()).hexdigest()
    )
    assert SAVED["receivers"] == [0, 1279]
    assert SAVED["station"] == [1033, 1038] and SAVED["reset_labels"] == [124, 130]
    assert (SAVED["first"], SAVED["last"], len(X)) == (131, 161, 31)
    assert SAVED["equations"] == 11 and SAVED["precision"] == 512
    budget = SAVED["right_inverse_entry_sum_upper"]
    residual = Q(SAVED["residual_upper_in_1e_minus16"], 10**16)
    r = Q(1, 10**10)
    slope = 4 * budget**2 * r
    assert slope < 1 and residual + slope * r < r
    assert budget * r < RADIUS == Q(1, 10**7)
    # The interval theorem corrects the small residual of this rational centre.
    assert 0 < abs(sum(X) + 1) <= residual
    assert min(1 + dx - RADIUS for dx in X) > 0


def gates(info, data, h, reset):
    """Identify the native ports by edge colours independently of the reader."""
    edges, _, ids, _ = memory.chart(info)
    assert np.flatnonzero((ids == 328).any(1)).tolist() == [1033, 1038]
    colour = weave.colours(3)
    with np.load(HERE / "rate_openings.npz") as z:
        columns, readings = z["edges"].tolist(), z["opening"]
    assert columns == [325, 326, 328, 1376, 1717]
    assert data["sign"][reset - 1, h] != 0
    products = []
    for i in range(reset, 160):
        words = data["words"][i, h]
        old, peer, new = [words // k % 3 for k in (27, 9, 3)]
        assert not (((old + peer) % 2 == 1) & (old != new)).any()
        assert not ((old != new).any() and new[-1] == 1)
        assert data["sign"][i, h] == 0
        product = np.eye(5)
        for j in data["labels"][i, h]:
            (e,) = np.intersect1d(ids[h], ids[j])
            u, v = edges[e]
            port = weave.FACE[(colour[u] ^ colour[v]) - 1]
            lo, hi = readings[i, columns.index(e)]
            z = np.sign(j - h) * (lo - hi) / np.sqrt(12)
            product = ports.pulse(port, z) @ product
        products.append(product)
    # Stop immediately after the free rotation on 161. The contacts and
    # sign at 1038 on that write are already downstream of the equality.
    assert data["sign"][160, 1038] != 0
    return products + [np.eye(5)]


def propagate(products, reset, dx):
    """Five-level operator in the ordinary lab frame, with its tangents."""
    axis = -1j * spindle.THETA * spindle.G
    u = np.eye(5)
    insertions = []
    for t, pulses in enumerate(products, reset + 1):
        if t >= 131:
            insertions.append(u.conj().T @ axis @ u)
            u = expm(axis * (1 + dx[t - 131])) @ u
        else:
            u = spindle.STEP @ u
        u = pulses @ u
    assert t == 161
    return u, u @ np.array(insertions)


def test_full_hand_and_derivatives():
    info, data = retime.link.packet.load()
    assert info["level"] == 3 and retime.link.packet.KEY == "L3-1663001"
    assert data["sign"].shape == (443, 1280)
    dx = np.array(X, float)
    lam = -1j * spindle.THETA * spindle.RATIO
    phase = np.exp(lam * dx.sum())
    jac = [np.ones(len(dx))]
    for h, (reset, pulse) in zip(SAVED["station"], retime.pulses(), strict=True):
        products = gates(info, data, h, reset)
        ordinary, _ = propagate(products, reset, np.zeros_like(dx))
        candidate, derivative = propagate(products, reset, dx)
        flat, _ = propagate(products, reset, np.full_like(dx, -1 / 31))
        target = ordinary @ weave.PLUS
        assert np.linalg.norm(candidate @ weave.PLUS - phase * target) < 1e-12
        assert abs(np.vdot(target, flat @ weave.PLUS)) < 1 - 1e-5

        # Resolve the columns in the ordinary basis only after propagating
        # the full operators. Remove the common doublet phase and its slope.
        inv = ordinary.conj().T / phase
        value = (inv @ candidate)[:, 0]
        slopes = (inv @ derivative)[:, :, 0] - lam * value
        z = np.column_stack([value, slopes.T])
        rows = np.vstack((z[:3].imag, z[1:3].real))
        with ctx.workprec(512):
            x = [arb(v.numerator) / v.denominator for v in X]
            certified = retime.station(reset, pulse, x)
            expected = [[float(y) for y in row] for row in certified]
        np.testing.assert_allclose(rows, expected, atol=1e-12, rtol=0)
        jac.extend(rows[:, 1:])
    assert np.linalg.matrix_rank(jac) == 11
    assert (
        np.ceil(abs(np.linalg.pinv(jac)).sum())
        == SAVED["right_inverse_entry_sum_upper"]
    )


def test_exact_reciprocal_labels():
    timings = json.loads((HERE / "tetra.json").read_bytes())
    assert timings["sites"] == [4, 328, 529, 1914]
    launch = [timings["known_firsts"][0][0]] + [
        timings["cases"][str(site)]["launch"] for site in timings["sites"][1:]
    ]
    assert launch == [174, 2, 3, 2]

    # All endpoints lie outside the open retimed interval. Every root
    # satisfying the sum equation gives exactly these same rational dates.
    def date(i, t):
        if i != 1 or t < 131:
            return Q(t)
        assert t >= 161 and SAVED["total_change"] == -1
        return Q(t - 1)

    for i, j in permutations(range(4), 2):
        arrival = launch[i] + timings["directed"][i][j]
        travel = date(j, arrival) - date(i, launch[i])
        assert travel == (13 if {i, j} == {0, 1} else 14)
