"""Native short echo, physical terminal opening and their local calibrations."""

from dataclasses import dataclass
from math import atan2, pi

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from model.executable_model import federation

from ... import experiment, schedule
from .. import verify


ORDERING = verify.UNLIKE_COST
REFERENCE = verify.private(5, 2)
TOLERANCE = 3e-11


@dataclass(frozen=True)
class Calendar:
    """Durations of the physical guard and terminal aperture."""

    intra: float
    inter: float
    wait: float
    g: complex
    tip: float
    tip_wait: float
    open_wait: float
    survival: float
    exchange: float
    open_error: float

    @property
    def period(self):
        return self.intra + self.inter + 2 * self.wait + self.tip + 2 * self.tip_wait


def local_echo(duration):
    wait, g = verify.link_phases(duration)
    half = expm(-0.5j * duration * verify.blank((5, 6)))
    wait_gate = np.diag(verify.private_wait((5, 6), wait))
    echo = wait_gate @ half @ wait_gate @ half
    intended = np.exp(-1j * ORDERING * duration * verify.DIFFERENCE)
    intended *= g ** np.asarray([0, 1, 1, 2])
    np.testing.assert_allclose(echo, np.diag(intended), atol=TOLERANCE, rtol=0)
    return wait, g, echo


def terminal_open(duration, wait, balanced_echo):
    pulse = expm(-1j * duration * verify.blank((5, 6)))
    average = np.exp(-1j * duration * (ORDERING + REFERENCE / 2))
    a, b = pulse[1, 1] / average, pulse[1, 2] / average
    np.testing.assert_allclose(pulse[2, 2] / average, a.conjugate(), atol=TOLERANCE, rtol=0)
    np.testing.assert_allclose(b.real, 0, atol=TOLERANCE, rtol=0)
    open_wait = (pi - atan2(a.imag, a.real)) / REFERENCE
    w = np.diag(verify.private_wait((5, 6), open_wait))
    active = w @ pulse @ w
    # Align the opened link and its neighboring guarded links at a common end.
    longest = max(wait, open_wait)
    padding = np.diag(verify.private_wait((5, 6), 2 * (longest - open_wait)))
    active = padding @ active
    idle = np.diag(verify.private_wait((5, 6), 2 * (longest - wait)))
    padded = idle @ balanced_echo
    mixing = np.eye(4, dtype=complex)
    mixing[1:3, 1:3] = [[abs(a), -b], [-b, abs(a)]]
    residual = float(np.linalg.norm(active - mixing @ padded, ord=2))
    # Removing a shared full-guide private wait costs at most its phase range
    # on the selected two-port block. Other balanced dimers acquire a scalar.
    padded_mixing = float(np.linalg.norm(idle @ mixing - mixing @ idle, ord=2))
    return open_wait, float(abs(a)), float(abs(b)), residual + padded_mixing


def calibrated(duty):
    j, h = experiment.couplings(verify.CONTRAST)
    intra = schedule.DELTA
    inter = duty * intra * h / j
    wait, g, internal = local_echo(inter)
    tip, tip_wait = pin_for_phase(atan2(g.imag, g.real))
    open_wait, survival, exchange, finite_error = terminal_open(inter, wait, internal)
    return Calendar(intra, inter, wait, g, tip, tip_wait, open_wait, survival,
                    exchange, finite_error + 2e-12)


def pin_for_phase(phase):
    """Shortest closed link sequence selecting a single end rail's phase."""
    assert 0 < phase <= pi

    def residual(duration):
        _, tip_g = verify.link_phases(duration)
        return ORDERING * duration + atan2(tip_g.imag, tip_g.real) - phase

    # F'(u) >= ORDERING on this small branch. The shortest positive solution
    # lies before phase / ORDERING, up to the endpoint phase arithmetic.
    tip = brentq(residual, 0, 2 * phase / ORDERING, xtol=1e-20, rtol=1e-14)
    tip_wait, tip_g, _ = local_echo(tip)
    pin_phase = tip_g * np.exp(1j * ORDERING * tip)
    np.testing.assert_allclose(pin_phase, np.exp(1j * phase), atol=TOLERANCE, rtol=0)
    return tip, tip_wait


def geometry(length, parent=False):
    board = federation(2)
    _, path, _ = experiment.guide(board)
    rails = tuple(path[1 : 1 + 2 * length])
    degrees = tuple(int(board.degree[port]) for port in rails)
    assert len(rails) == 2 * length and len(set(rails)) == len(rails)
    assert all(b in board.neighbours[a] for a, b in zip(rails[:-1], rails[1:], strict=True))
    assert all(a == b for a, b in zip(degrees[::2], degrees[1::2], strict=True))
    assert all({a, b} == {5, 6} for a, b in zip(degrees[1:-1:2], degrees[2::2], strict=True))
    assert degrees[0] == degrees[-1] == 6
    forbidden = set(rails) if not parent else set(path[1:-1])
    pins = []
    for rail in (rails[0], rails[-1]):
        other = min(p for p in board.neighbours[rail]
                    if board.degree[p] == 5 and p not in forbidden)
        pins.append(other)
        forbidden.add(other)
    return board, rails, degrees, pins
