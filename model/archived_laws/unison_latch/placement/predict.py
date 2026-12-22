"""Use only the delivered Latch calibration for the four analyser settings."""

from itertools import product
from math import factorial, pi, prod, sqrt
from pathlib import Path
import json

from mpmath import iv
import numpy as np

from ...chime import ports
from ...unison_reply import packet
from .. import acquire, forecast

HERE = Path(__file__).parent
FILE = HERE / "forecast.json"
RAY = ((15622638, 2799318), (15299262, -10569991), (-75437438, -60922064))
PROBES = ((0, 0, 0), (1 / 31, 0, 0), (0, 1 / 31, 0), (0, 0, (2 - sqrt(3)) / 93))
SLOPE = 0.016
PORTS = (1, 1, 5, 0)


def opening():
    key, _, calibration = next(acquire.load("fit"))
    if key != ("random", 0, 0, 202612740, None):
        raise ValueError("wrong opening")
    return calibration


def angles():
    info, tape, _ = opening()
    report, incoming, mesh = forecast.response(info, tape)
    edges = [3, 3, 2, 27]
    np.testing.assert_array_equal(mesh.pair[edges], [[3, 4], [3, 4], [2, 3], [3, 8]])
    np.testing.assert_array_equal(mesh.port[edges], PORTS)
    return (-report["turn"], -incoming[3], -incoming[2], incoming[27])


def transport(turns, a, b, d):
    """Chronological product. Fractions a,b are elapsed, d is lost."""
    if min(a, b, d) < 0 or a + b + d > 1:
        raise ValueError("invalid clock placement")
    axis = np.outer(ports.N[1], ports.N[1])

    def tick(t):
        return axis + np.exp(-1j * pi * t / 6) * (np.eye(3) - axis)

    k, link, u, v = (
        ports.pulse(p, angle)[:3, :3] for p, angle in zip(PORTS, turns, strict=True)
    )
    return tick(b) @ v @ tick(a) @ u @ link @ k @ tick(1 - a - b - d)


def settings(turns):
    ray = np.array([complex(x, y) for x, y in RAY])
    ray /= np.linalg.norm(ray)
    base = transport(turns, 0, 0, 0)
    rays, probabilities = [], []
    for index, placement in enumerate(PROBES):
        gate = transport(turns, *placement)
        vector = base @ gate.conj().T @ ray if index else ray
        rays.append(np.pad(vector, (0, 2)))
        probabilities.append(float(abs(np.vdot(ray, gate[:, 0])) ** 2 / 2))
    return rays, probabilities


def conjugate(value):
    # mpmath 1.3.0's iv.mpc.conjugate uses scalar negation on an interval.
    return iv.mpc(value.real, -value.imag)


def frequencies(turns):
    """Independent interval calculation using exact icosahedral directions."""
    unit = iv.eye(3)
    g = (1 + iv.sqrt(5)) / 2
    scale = iv.sqrt(1 + g * g)
    n1, n5, n0 = [iv.matrix(v) / scale for v in ([1, g, 0], [g, 0, 1], [0, 1, g])]
    p = n1 * n1.T

    def pulse(axis, angle):
        x, y, z = axis
        cross = iv.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        helix = (unit - axis * axis.T - cross * 1j) / 2
        window = iv.mpf(float(angle)) + iv.mpf(["-1e-10", "1e-10"])
        return unit + helix * (iv.exp(window * 1j) - 1)

    k, link, u, v = (
        pulse(axis, t) for axis, t in zip((n1, n1, n5, n0), turns, strict=True)
    )
    first = u * link * k
    last = v * first
    s1 = first.T.apply(conjugate) * p * first
    s2 = last.T.apply(conjugate) * p * last
    z = (p + (unit - p) * iv.exp(-1j * iv.pi / 6))[:, 0]
    r = iv.matrix([iv.mpc(x, y) for x, y in RAY])
    r = r / iv.sqrt(sum(x * x + y * y for x, y in RAY))
    for a, b, e in product((0, 1), repeat=3):
        part = (
            (s2 if b else unit - s2) * (s1 if a else unit - s1) * (p if e else unit - p)
        )
        yield (a - e, b - e, -e), (r.T.apply(conjugate) * last * part * z)[0]


def enclose(turns):
    """Lower bounds for multinomial-normalized coefficients on every ray."""
    terms = list(frequencies(turns))
    squares = {}
    for m, c in terms:
        for n, f in terms:
            freq = tuple(x - y for x, y in zip(m, n, strict=True))
            squares[freq] = squares.get(freq, 0) + c * conjugate(f) / 2

    # Group the squared modulus first. Each derivative has one common i^n.
    floors = ["0.01649", "0.00209", "-0.00076", "-0.00049", "-0.00001", "-0.00001"]
    for degree, floor in enumerate(floors, start=1):
        factor = (1j**degree) * (iv.pi / 6) ** degree / factorial(degree)
        for powers in product(range(degree + 1), repeat=3):
            if sum(powers) != degree:
                continue
            value = sum(
                weight * prod(f**p for f, p in zip(freq, powers, strict=True))
                for freq, weight in squares.items()
            )
            if not ((value * factor).real > iv.mpf(floor)):
                raise ArithmeticError((powers, value * factor))
    # The centered projector norm is 1/2. The three rotation speeds sum
    # to at most twice the tick rate. Squaring doubles the derivative bound.
    tail = (iv.pi / 3) ** 7 / (2 * factorial(7))
    if not (
        tail < iv.mpf("0.00014")
        and sum(map(iv.mpf, floors[1:])) > tail
        and iv.mpf(floors[0]) > SLOPE
    ):
        raise ArithmeticError("insufficient uniform bound")
    return dict(coefficient_floors=floors, tail_upper=0.00014, slope=SLOPE)


def certificate(turns):
    old = iv.dps
    try:
        iv.dps = 35
        return enclose(turns)
    finally:
        iv.dps = old


def predictions():
    turns = angles()
    _, probabilities = settings(turns)
    return dict(
        calibration=packet.digest(acquire.paths("fit")[0]),
        plan=packet.digest(HERE / "PLAN.md"),
        angles=list(turns),
        placements=[list(p) for p in PROBES],
        thresholds=probabilities,
        bound=certificate(turns),
    )


if __name__ == "__main__":
    data = predictions()
    print(data)
    if FILE.exists() and json.loads(FILE.read_bytes()) != data:
        raise ValueError("forecast changed")
    if not FILE.exists():
        FILE.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
