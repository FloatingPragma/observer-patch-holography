"""Sequential one-shot bookings and joint terminal measurements on a cell path."""

from functools import cache
from itertools import product

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell


@cache
def routes():
    start = 0
    paths = [(start,)]
    frontier = paths
    seen = {start}
    for _ in range(3):
        frontier = [
            p + (q,)
            for p in frontier
            for q in sorted(cell().neighbours[p[-1]])
            if q not in seen
        ]
        seen.update(p[-1] for p in frontier)
        paths = paths + frontier
    return tuple(sorted(p for p in paths if len(p) >= 3))


@cache
def body(port, circular=False):
    v = law.port_vectors()[0][port]
    v = v / np.linalg.norm(v)
    if circular:
        _, frame = np.linalg.eigh(1j * law.hat(v))
        return frame[:, 2]
    return v


@cache
def turn(a, b):
    u = law.seam_kraus((a, b), np.sqrt(2))[0][:3, :3]
    if np.max(abs(u.imag)) > 1e-14:
        raise ArithmeticError("The booked propagator violates the real-sector premise")
    return u.real


def overlap(left, right):
    return float(abs(np.vdot(left, right)) ** 2)


def ensemble(path, relay, terminal, source, positive):
    """List every public booking history over the independently prepared payloads."""
    materials = [source, *(body(k) for k in path[1:-1]), terminal]
    if relay in ("positive_relay", "negative_relay"):
        materials[1] = positive if relay == "positive_relay" else positive.conj()
    histories = [((), 1.0, materials)]
    for i, (a, b) in enumerate(zip(path, path[1:])):
        following = []
        for word, mass, kets in histories:
            p = min(1, max(0, (1 - overlap(kets[i], kets[i + 1])) / 2))
            for active, rate in enumerate((1 - p, p)):
                left, right = kets[i : i + 2]
                if active:
                    u = turn(a, b)
                    left, right = u @ left, u @ right
                if relay == "exchange_control":
                    left, right = right, left
                out = kets.copy()
                out[i : i + 2] = [left, right]
                following.append((word + (active,), mass * rate, out))
        histories = following
    if [w for w, _, _ in histories] != list(product((0, 1), repeat=len(path) - 1)):
        raise ArithmeticError("The booking tree is incomplete")
    return histories


def probabilities(histories, source, terminal, positive, analyzer):
    total = []
    for _, weight, material in histories:
        kept = overlap(source, material[0])
        far = material[-1]
        if analyzer == "return":
            hit = overlap(terminal, far)
            response = [hit, 1 - hit]
        elif analyzer == "helicity":
            up, down = overlap(positive, far), overlap(positive.conj(), far)
            response = [up, 1 - up - down, down]
        else:
            raise ValueError(analyzer)
        total.append(weight * np.outer([kept, 1 - kept], response))
    a = np.asarray(total)
    if np.min(a) < -1e-13 or not np.isclose(a.sum(), 1, rtol=0, atol=2e-13):
        raise ArithmeticError("Incomplete joint terminal table")
    return np.maximum(a, 0)
