"""Direct half-normal quadrature and a forward two-copy check on actual returns."""

from functools import cache

import numpy as np
import pytest
from scipy.special import roots_legendre

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_weave.law import PLUS, TEST, setup
from ..audit import _tick
from . import forecast, observe, prepare


# Integrate on [0,10]. Omitted half-normal probability is below 1.6e-23.
_nodes, _weights = roots_legendre(80)
ANGLES = 5 * (_nodes + 1)
WEIGHT = 5 * _weights * np.sqrt(2 / np.pi) * np.exp(-(ANGLES**2) / 2)
IDENTITY = np.eye(5, dtype=complex)


@cache
def _rotations(port, direction):
    return np.array([ports.pulse(port, direction * x) for x in ANGLES])


def _integrate(rho, operators):
    result = operators @ rho @ operators.conj().transpose(0, 2, 1)
    return np.einsum("i,ijk->jk", WEIGHT, result)


@pytest.mark.parametrize("sign", [-1, 1])
def test_entire_one_copy_channel(sign):
    assert abs(WEIGHT.sum() - 1) < 5e-14
    for axis in range(12):
        gates = _rotations(axis, sign)
        # Test on a complete matrix basis including non-Hermitian units.
        for unit in np.eye(25, dtype=complex).reshape(25, 5, 5):
            np.testing.assert_allclose(
                forecast.average(unit, axis, sign, 1),
                _integrate(unit, gates),
                atol=1e-13,
                rtol=0,
            )


@pytest.mark.parametrize("station", [0, 1])
def test_two_angles_by_explicit_grid(station):
    # Include a noncommuting known turn and both detector conventions.
    initial = ports.pulse(4, -1.4) @ PLUS
    between = ports.pulse(6, 1.1)
    effect = TEST[station].conj() @ ports.pulse(3, 2.3)
    x, z = 0.6, 1.2

    def amplitudes(u, v):
        return np.abs((effect @ v) @ (between @ (u @ initial).T)) ** 2

    X = _rotations(1, -1)
    Z = _rotations(0, 1)
    actual_x = ports.pulse(1, -x)
    actual_z = ports.pulse(0, z)
    # Rows index reply settings, columns index launch settings.
    grid = amplitudes(X, Z)
    centered = (
        grid
        - (grid @ WEIGHT)[:, None]
        - (WEIGHT @ grid)[None, :]
        + WEIGHT @ grid @ WEIGHT
    )
    d2 = WEIGHT @ centered**2 @ WEIGHT
    assert d2 > 1e-6
    p = amplitudes(actual_x, actual_z)
    launch = amplitudes(X, actual_z) @ WEIGHT
    reply = WEIGHT @ amplitudes(actual_x, Z)
    both = WEIGHT @ grid @ WEIGHT
    seq = [
        ("turn", ports.pulse(4, -1.4), None),
        ("launch", actual_x, (1, -1)),
        ("turn", between, None),
        ("reply", actual_z, (0, 1)),
        ("turn", ports.pulse(3, 2.3), None),
    ]
    predicted = forecast.probabilities(seq, station)
    expected = dict(
        p=p,
        skip=p,
        launch=launch,
        reply=reply,
        both=both,
        d=p - launch - reply + both,
        d2=d2,
    )
    assert predicted == pytest.approx(expected, abs=1e-12)
    # An arbitrary additive null has unit expected joint factor.
    null = 0.4 + 0.1 * np.cos(ANGLES[:, None]) + 0.2 * np.sin(ANGLES[None, :])
    factor = (null * (1 + centered) ** 2 + (1 - null) * (1 - centered) ** 2) / (1 + d2)
    assert WEIGHT @ factor @ WEIGHT == pytest.approx(1.0, abs=2e-13)


def _actual_sequence(info, tape, row):
    """Replay native link updates and unitary gates using the actual appointments."""
    mesh = connection.Mesh(info)
    axes = setup(info)[-1]
    low, high = mesh.ends.T
    codes = sphere._codes(info).reshape(len(info["faces"]), -1, 3).astype(int)
    for t in range(1, row["t"] + 1):
        lab = tape["lab"][t - 1]
        slot = (lab[low] == high[:, None]).argmax(axis=1)
        word = codes[low, t - 1, slot]
        gains = word // 3 % 3 - word // 27
        theta = np.sqrt(connection.S) * (tape["lo"][t - 1] - tape["hi"][t - 1]) / 2
        if t == 1:
            c = np.expm1(1j * theta)[:, None, None]
            links = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
            electric = np.zeros_like(links)
        yield None, _tick(), None
        for stamp, e, i, j, k, _, c, _ in row["events"]:
            if stamp != t:
                continue
            assert codes[i, t - 1, k] == c and lab[i, k] == j
            alpha = theta[e] if i < j else -theta[e]
            marker = "launch" if t == 2 else ("reply" if t in row["dwell"] else None)
            gate = ports.pulse(axes[e], alpha)
            rotations = _rotations(axes[e], int(np.sign(alpha))) if marker else None
            yield marker, gate, rotations
            if (c // 27 + c // 9 % 3) % 2 and gains[e]:
                yield None, links[e] if i < j else links[e].conj().T, None
        if t < row["t"]:
            links, electric = mesh.step(links, electric, gains)


def _forward(gates, detector, hidden, shared=None):
    """Integrate one or two full copies through all gates, without a split."""
    start = PLUS
    if shared is not None:
        start = np.kron(start, start)
        detector = np.kron(detector, detector)
    rho = np.outer(start, start.conj())
    for marker, gate, rotations in gates:
        if marker not in hidden:
            unitary = gate if shared is None else np.kron(gate, gate)
            rho = unitary @ rho @ unitary.conj().T
        elif shared is None:
            rho = _integrate(rho, rotations)
        elif marker in shared:
            # The same quadrature node drives both copies of this gate.
            joint = np.einsum("nij,nkl->nikjl", rotations, rotations).reshape(
                len(WEIGHT), 25, 25
            )
            rho = _integrate(rho, joint)
        else:
            # Independent magnitudes in each copy. Integrate one at a time.
            rho = _integrate(rho, np.kron(rotations, IDENTITY))
            rho = _integrate(rho, np.kron(IDENTITY, rotations))
    assert abs(np.trace(rho) - 1) < 1e-11
    return float(np.vdot(detector, rho @ detector).real)


def test_actual_turns():
    first, second = prepare.read(prepare.FIRST)[:2]
    rows = observe.routes(first[0], first[1]["lab"])
    info, tape = second[:2]
    # No sign input. Compare a shorter and a longer measured hold on one settled start.
    samples = [
        min(rows, key=lambda r: len(r["dwell"])),
        max(rows, key=lambda r: len(r["dwell"])),
    ]
    assert len(samples[0]["dwell"]) < len(samples[1]["dwell"])
    both = {"launch", "reply"}
    for row in samples:
        gates = list(_actual_sequence(info, tape, row))
        detector = TEST[row["j"] % 2]
        actual = forecast.predictions(first[0], first[1], [row])[0]
        for key, hidden in [
            ("p", set()),
            ("launch", {"launch"}),
            ("reply", {"reply"}),
            ("both", both),
        ]:
            assert actual[key] == pytest.approx(
                _forward(gates, detector, hidden), abs=1e-10
            )

        def second_moment(shared):
            return _forward(gates, detector, both, shared)

        # Orthogonal projection identity for independent launch and reply variables.
        independent = second_moment(set())
        assert independent == pytest.approx(actual["both"] ** 2, abs=1e-10)
        d2 = (
            second_moment(both)
            - second_moment({"launch"})
            - second_moment({"reply"})
            + independent
        )
        assert actual["d2"] == pytest.approx(d2, abs=1e-10)


def test_setting_off_path():
    info, tape, _, _ = prepare.read(prepare.FIRST)[0]
    row = observe.routes(info, tape["lab"])[0]
    predicted = forecast.predictions(info, tape, [row])[0]
    visited = {i for event in row["events"] for i in event[2:4]}
    e = next(
        e
        for e, pair in enumerate(connection.Mesh(info).ends)
        if visited.isdisjoint(pair)
    )

    def change(t, edge):
        # Calibration perturbation only. Keep the order, mean and winner fixed.
        altered = dict(tape, lo=tape["lo"].copy(), hi=tape["hi"].copy())
        delta = (tape["lo"][t - 1, edge] - tape["hi"][t - 1, edge]) / 2
        assert delta != 0 and t > 1
        altered["lo"][t - 1, edge] += delta
        altered["hi"][t - 1, edge] -= delta
        return forecast.predictions(info, altered, [row])[0]

    assert change(2, e) == predicted
    marked = change(*row["reply"][0])
    assert abs(marked["p"] - predicted["p"]) > 1e-10
    for key in ("reply", "both", "d2"):
        assert marked[key] == pytest.approx(predicted[key], abs=1e-12)
