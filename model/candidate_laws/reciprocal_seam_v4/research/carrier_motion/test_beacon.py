"""Check raw records against the uncompressed 108-dimensional action."""

from functools import cache
from itertools import product
from math import atanh, cos, hypot, pi, sqrt

import numpy as np
import sympy as sp
from scipy.linalg import expm

from ... import charts
from . import beacon_echo as echo
from . import beacon_motion as motion
from . import beacon_reading as b
from . import beacon_source as src
from .test_motion import same, saved

# Explicit lower label 5 plus all 27 colour assignments. Rebuild on this
# direct sum without Sector, any orbit reduction, or any calibrated gains.
M = "PKVW"
WORDS = [
    w
    for h in range(4)
    for w in product((1, 2, 3, 5), repeat=4)
    if w.count(5) == 1 and w[h] == 5
]
I = np.eye(108)


@cache
def steps():
    prices = [sum((3 if i == 5 else -1) ** 2 for i in w[1:]) / 108 for w in WORDS]
    out = [I]
    for j in (1, 2, 3):
        order = [0, 1, 2, 3]
        order[0], order[j] = j, 0
        perm = [WORDS.index(tuple(w[i] for i in order)) for w in WORDS]
        eig, x = np.linalg.eigh(np.diag(prices) + pi / 4 * (I - I[perm]))
        gate = (x * np.exp(-1j * eig)) @ x.T
        out.append(gate @ out[-1])
    for k in range(4, 16):
        out.append(out[k - 3] @ out[3])
    return out


def test_field_and_pulses():
    data = src.read()
    f = data["field"]
    D = sp.diag(*f["weights"]).inv()
    L = sp.Matrix(f["laplacian"])
    mat = sp.Matrix(f["incidence"]).T
    S, T = mat[:, :3], mat[:, 3:]
    assert S * sp.ones(3, 1) == sp.zeros(7, 1) and T.T * D * S == sp.zeros(2, 3)
    table = 4 * T.T * D * L * D * S / 81
    assert table == sp.diag(sp.Rational(1, 324), sp.Rational(2, 243)) * sp.Matrix(
        [[-7, -3, 10], [-2, -1, 3]]
    )
    levels = saved("beacon_calibration")["profiles"]
    assert [levels[l] for l in M] == [
        [[0, 0], a] for a in ([0, 0], [-22, -17], [-9, -8], [32, 25])
    ]
    for j, l in enumerate(M[1:]):
        assert [round(1024 * z) for z in table[:, j]] == levels[l][1]
    same(echo.make(), saved("beacon_echo"))
    rows = saved("beacon_echo")["experiments"]
    assert rows[0]["ports"] == {"P": 8, "K": 1, "V": 3}
    assert rows[3]["ports"] == {"P": 8, "K": 10, "V": 10}
    for row, d in zip((rows[0], rows[3]), ([2, 3, 4, 5], [4, 5, 2, 3]), strict=True):
        assert [
            row["returns"][a][k][0] for a in ("KP", "KV") for k in ("odd", "even")
        ] == d


def projector(i, p, n):
    P = charts.booked_generators()[:, :3, :3]
    k = [0, 3, 1, 10][i]
    turn = expm(1j * n * pi / 2 * (P[k] - P[k].conj())) if i else np.eye(3)
    return turn @ P[p] @ turn.conj().T


def pair_observables(pair, panel):
    i, j = map(M.index, pair)
    h = M.index(panel["lower"])
    (k,) = set(range(4)) - {i, j, h}
    labels = [[w[i], w[j], w[k]] for w in WORDS if w[h] == 5]
    order = [h * 27 + labels.index(list(z)) for z in product((1, 2, 3), repeat=3)]
    u = steps()[panel["stop"]][:, order]
    effects = []
    flip = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    for l in range(4):
        part = u[l * 27 : (l + 1) * 27]
        e = (part.conj().T @ part).reshape(9, 3, 9, 3).trace(axis1=1, axis2=3) / 3
        assert np.max(abs(e - e[1, 1] * np.eye(9) - e[1, 3] * flip)) < 1e-12
        effects.append(e)
    return np.array(effects)


def test_field_gains_and_all_questions():
    raw = saved("beacon_calibration")
    cases = [(k, v, False) for k, v in raw["joint_reports"].items()]
    cases += [
        ("PK", raw["controls"]["too_early"], False),
        ("KV", raw["controls"]["turn_K_back"], True),
    ]
    for pair, panel, reverse in cases:
        i, j = map(M.index, pair)
        e = pair_observables(pair, panel)
        for n in range(1, panel["stop"]):
            early = pair_observables(pair, {**panel, "stop": n})
            assert max(abs(early[:, 1, 3])) < 1e-12

        def law(n, sign, i=i, j=j, e=e, reverse=reverse):
            rho = np.zeros((9, 9), complex)
            for p in range(12):
                u = projector(i, p, -n if reverse else n)
                v = projector(j, p, n)
                rho += np.kron(u, v if sign == 1 else v.conj()) / 12
            a, b1, c, d = (e @ rho).trace(axis1=1, axis2=2).real
            return np.array([[d, a], [b1 + c, 0]])

        for name, truth in (
            ("equal", law(0, 1)),
            ("opposite", law(0, -1)),
            ("plus", 0.8 * law(1, 1) + 0.2 * law(2, -1)),
            ("minus", 0.8 * law(1, -1) + 0.2 * law(2, 1)),
        ):
            freq = np.array(panel["joint"][name]) / b.N
            assert freq[1, 1] == 0 and abs(freq - truth).max() < b.EPS
    # Neither alternative lower launch gives a visible PK contrast by four.
    for l in "VW":
        assert (
            max(abs(pair_observables("PK", {"lower": l, "stop": 4})[:, 1, 3])) < 1e-12
        )


def test_clock_reference_and_coherent_recurrence():
    g, d = pi / 4, 1 / 27
    a = hypot(g, d)
    h, c = d / a, cos(2 * a)
    axis = np.array([[d, g], [g, -d]]) / a
    launch = np.diag([1, 0])
    u = expm(1j * a * axis)
    turns = [np.linalg.matrix_power(u, k) for k in range(4)]
    mix = sum(
        w * op @ launch @ op.conj().T
        for w, op in zip((1, -2 * c, 1), turns[:3], strict=True)
    ) / (2 - 2 * c)
    assert abs(mix - (np.eye(2) + h * axis) / 2).max() < 1e-14
    eig, x = np.linalg.eigh(mix)
    t = a / atanh(h)
    flow = (x * np.exp(1j * t * np.log(eig))) @ x.T.conj()
    assert abs(flow / flow[0, 1] - u / u[0, 1]).max() < 1e-12
    assert (
        abs((launch @ u @ launch @ u.conj().T - u @ launch @ u.conj().T @ launch)[1, 0])
        > 0.49
    )
    for row in saved("beacon_calibration")["pair_changes"].values():
        assert (
            abs(np.array(row) / b.N - [abs(op[1, 0]) ** 2 for op in turns[1:]]).max()
            < b.EPS
        )
    for s in saved("beacon_forecast")["forecasts"].values():
        for clock in s["clock"].values():
            lo, hi = clock["interval_bounds"]
            assert lo < t < hi
        assert s["least_eigenvalue"] > 0.1055
        assert np.max(abs(np.array(s["squares"])[1:, 0] - 1)) < b.SQUARE
        for i, j in ((1, 2), (2, 3), (1, 3)):
            assert abs(s["squares"][i][j] - 2 - 2 / sqrt(5)) < b.SQUARE
    truth = np.array([(abs(u[:, 0]) ** 2).reshape(4, 27).sum(axis=1) for u in steps()])
    data = saved("beacon_checks")
    assert abs(np.array(data["locations"]) / motion.N - truth).max() < motion.ERR
    for a in saved("beacon_tracks")["quiet"].values():
        assert abs(np.array(a) / motion.N - truth[:, 0]).max() < motion.ERR
    # Removing the spectator-relative phase preserves every isolated clock test.
    y = np.eye(4, dtype=complex)[0]
    for k in range(4):
        idx = [0, 1 + k % 3]
        y[idx] = u @ y[idx]
    assert abs(abs(y[0]) ** 2 - truth[4, 0]) > 0.01


def test_every_journal():
    same(b.make(), saved("beacon_forecast"))
    same(motion.make(), saved("beacon_report"))
    raw = saved("beacon_tracks")
    x = abs(steps()[1][27, 0]) ** 2
    paths = {(0,): 1}
    for k in range(9):
        j = 1 + k % 3
        new = {}
        for a, p in paths.items():
            if a[-1] in (0, j):
                new[a + (j - a[-1],)] = p * x
                new[a + (a[-1],)] = p * (1 - x)
            else:
                new[a + (a[-1],)] = p
        paths = new
        if k < 8:
            assert all(len(set(a)) < 4 for a in paths)
    assert len(paths) == len(raw["journal"]) == 41
    for h, r, _, _, count in raw["journal"]:
        a = tuple(motion.route(h, True))
        assert a == tuple(motion.route(r, False))
        assert abs(count / motion.N - paths.pop(a)) < motion.ERR
    assert not paths
    (witness,) = saved("beacon_report")["monitored"]["spanning"]
    assert witness["path"] == "PKKKPVVVPW"
    assert abs(witness["count"] / motion.N - x**5) < motion.ERR


def test_all_direct_colour_receivers():
    """Contract the reduced transfer with the two explicit filters."""
    data = saved("beacon_checks")
    meas = data["colour_trials"]
    for pair, (n, ref, mixed) in data["direct"].items():
        i, j = map(M.index, pair)
        h = j if i == 0 else 0
        # Colour transfer tensor from input i to output j. Trace the two
        # remaining colours and sum over all terminal lower locations.
        start = sorted((w for w in WORDS if w[h] == 5), key=lambda w: (w[i], w))
        inp = [WORDS.index(w) for w in start]
        out = sorted((w for w in WORDS if w[j] != 5), key=lambda w: (w[j], w))
        op = steps()[n][np.ix_([WORDS.index(w) for w in out], inp)].reshape(3, 27, 3, 9)
        transfer = np.einsum("aubv,cudv->acbd", op, op.conj()) / 9
        values = []
        for t in range(3):
            r = 0
            for p in range(12):
                rho = projector(i, p, t)
                q = projector(j, p, t)
                r += np.einsum("acbd,bd,ca", transfer, rho, q - q.conj()).real / 12
            values.append(r)
        assert abs(2 * ref / meas - 1 - values[0]) < motion.COLOUR
        assert (
            abs(2 * mixed / meas - 1 - 0.8 * values[1] + 0.2 * values[2])
            < motion.COLOUR
        )


def test_one_stop_panel_and_blind_control():
    from . import beacon_panel, beacon_space

    panel = beacon_panel.make()
    same(panel, saved("beacon_panel"))
    moments = saved("beacon_moments")
    assert moments["panel_sha256"] == src.digest(beacon_panel.FILE)
    # Close the first two entries symbolically. Use incidence, including
    # all orientation signs, independent of the sample generator.
    I8 = sp.eye(8)
    Q = sp.Matrix.hstack(*(I8[:, i] - I8[:, j] for i, j in panel["pairs"]))
    D = sp.diag(*panel["areas"]).inv()
    L = sp.Matrix(panel["laplacian"])
    first = -D * Q[:, :3] * 4 / 9
    second = (3 * I8 - D * L / 9) * first
    bank = 972 * (Q[:, 3].T * first).col_join(Q[:, 4:].T * second)
    assert bank == sp.Matrix(
        [[432, -432, 0], [-21, -9, 30], [16, -16, 0], [0, 24, -24]]
    )
    for n, name in enumerate("HR"):
        reader = moments["readings"][name]
        x = bank[2 * n : 2 * n + 2, :]
        assert x[:, :2].inv() * x == sp.Matrix([[1, 0, -1], [0, 1, -1]])
        assert reader["calibration"] + [reader["fourth"]] == [[0, 0], *x.T.tolist()]
        assert reader["home"][:2] == reader["balanced"][:2]
        for k, row in reader["totals"].items():
            truth = (abs(steps()[int(k)][:, 0]) ** 2).reshape(4, 27).sum(axis=1)
            actual = beacon_space.locate(row, motion.N)
            assert abs(actual - truth).max() < motion.ERR
    same(beacon_space.make(), saved("beacon_space"))


def test_one_stop_map_and_transform():
    import pytest

    from . import beacon_space

    x = beacon_space.chart(1, 2 + 2 / sqrt(5))
    with pytest.raises(ValueError):
        beacon_space.chart(1, 3)
    m = np.array([[0, 0, 0], [1, 0, 1], [0, 1, 1], [-1, -1, 1]])
    cloud = []
    for counts in product(range(6), repeat=4):
        if sum(counts) == 5:
            row = counts @ m
            assert np.array_equal(beacon_space.locate(row, 5), np.array(counts) / 5)
            cloud.append(row / 5)
    # All 56 compositions against the 3D Gram. Every difference agrees.
    vec = np.array(cloud) @ x
    truth = np.array(cloud) @ np.linalg.inv(m[1:])  # leaf probabilities
    gram = (1 + 1 / sqrt(5)) * np.eye(3) - np.ones((3, 3)) / sqrt(5)
    assert abs(vec @ vec.T - truth @ gram @ truth.T).max() < 1e-12
    assert abs(x[2, 2] - 0.1875924741) < 1e-10
    a = np.array([[432, -432], [-21, -9]])
    c = np.array([[16, -16], [0, 24]])
    assert abs((c @ np.linalg.inv(a)) @ a - c).max() < 1e-12
