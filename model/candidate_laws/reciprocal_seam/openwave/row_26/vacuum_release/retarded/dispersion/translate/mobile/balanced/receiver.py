"""Two loop orderings, same neutral group, all contacts open."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from functools import cache
import argparse
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.standing import (
    modes,
    compare,
)
from .. import motion as m

HERE = Path(__file__).resolve().parent
K = compare.f.K
V = compare.f.V
START = ((-4, 2), (-2, 1), (-1, 2), (1, 1))
STOCK = (5, 2, 2, 2)
MOVES = (0, 2, 0, 1, 2, 1, 3, 3)
FACES = ((-1, 1), (0, 1))
PROGRAMS = ((0, 0, 0, 0, 1, 1, 1, 1), (0, 1, 0, 0, 1, 0, 1, 1))
Q = np.array([m.paths.CHARGE_THIRDS[STOCK[i]] for i in MOVES])


def route(x, y, face):
    ring = list(map(tuple, 3 * np.array(face) + m.MESH.V))
    i = ring.index(x)
    direction = 1 if ring[(i - 1) % 6] == y else -1
    p = [ring[(i + direction * k) % 6] for k in range(6)]
    assert p[-1] == y
    return p, direction


def exchange(word, flux, x, y):
    assert y in m.paths.k.neighbours(x)
    edge = tuple(sorted((x, y)))
    sign = 1 if x < y else -1
    out = m.paths.swap_term(
        word.get(x, m.UPPER), word.get(y, m.UPPER), sign * flux[edge]
    )
    flux[edge] = sign * out.flux
    for site, stock in [(x, out.left), (y, out.right)]:
        if stock == m.UPPER:
            word.pop(site, None)
        else:
            word[site] = stock


def build(choice):
    pos = list(START)
    word = dict(zip(START, STOCK, strict=True))
    assert sum(m.paths.CHARGE_THIRDS[t] for t in word.values()) == 0
    words = [word.copy()]
    flux = Counter()
    currents = [flux.copy()]
    turns = []
    for stock, side, q in zip(MOVES, choice, Q, strict=True):
        x = pos[stock]
        y = m.paths.forward(x)
        assert y not in word
        p, orientation = route(x, y, FACES[side])
        before = flux.copy()
        direct = word.copy()
        exchange(direct, before, x, y)
        for a, b in [*pairwise(p), *pairwise(p[-2::-1])]:
            # Only the four interior exchanges are retraced.
            exchange(word, flux, a, b)
        assert word == direct
        loop = Counter()
        ring = list(map(tuple, 3 * np.array(FACES[side]) + m.MESH.V))
        for u, v in pairwise(ring + ring[:1]):
            loop[tuple(sorted((u, v)))] = -q * orientation * (1 if u < v else -1)
        before.subtract(flux)
        before.update(loop)
        assert not any(before.values())
        words.append(word.copy())
        pos[stock] = y
        currents.append(flux.copy())
        turns.append(int(q) * orientation)
    assert pos == [(x, y + 3) for x, y in START]
    return words, currents, turns


@cache
def initial_field(edges):
    """Gauss minimum of the four stocks, including staggered zero momentum."""
    n = compare.f.PERIOD
    e = m.MESH.grid(n)[0]

    def sign(x):
        return 2 * (x[0] % 3) - 3

    def phi(x):
        return sum(
            m.paths.CHARGE_THIRDS[v]
            * (
                m.MESH.potential(e, np.array(x), np.array(y))
                + sign(x) * sign(y) / (12 * n * n)
            )
            for y, v in zip(START, STOCK, strict=True)
        )

    initial = (
        sum(
            m.paths.CHARGE_THIRDS[v] * phi(y) for y, v in zip(START, STOCK, strict=True)
        )
        / 108
    )
    return initial, np.array([phi(x) - phi(y) for x, y in edges])


def instrument():
    results = [build(choice) for choice in PROGRAMS]
    words = results[0][0]
    assert results[1][0] == words
    diag = np.array([m.diagonal(word) for word in words])
    assert diag[0] == diag[-1]
    edges = sorted(set().union(*(c.keys() for _, line, _ in results for c in line)))
    current = np.array(
        [[[c[e] for e in edges] for c in line] for _, line, _ in results], int
    )
    delta = current[0] - current[1]
    assert np.all(delta[2:6] == delta[2]) and np.all(delta[[0, 1, 6, 7, 8]] == 0)
    assert delta[2] @ delta[2] == 10
    # A common initial electric circulation on the boundary of two faces.
    bias = -2 * delta[2]
    lengths = ((current + bias) ** 2).sum(axis=-1)
    diff = lengths[0] - lengths[1]
    assert diff.tolist() == [0, 0, -16, 8, 16, 8, 0, 0, 0]
    amp = [1.0]
    for q in Q:
        amp.append(1 / (V ** (q * q) * amp[-1]))
    amp = np.array(amp)
    even, odd = diff * amp**2 @ np.array([[1, 0], [0, 1]] * 4 + [[1, 0]])
    shift = (-odd / even) ** 0.25
    amp[::2] *= shift
    amp[1::2] /= shift
    w = 1 / (amp @ amp)
    amp *= np.sqrt(w)
    np.testing.assert_allclose(amp[1:] * amp[:-1] * V ** (Q**2), w, rtol=2e-15)
    initial, e0 = initial_field(tuple(edges))
    squared = lengths @ (amp**2) / 108
    cross = (current + bias) @ e0 @ (amp**2) / 54
    work = squared + cross
    np.testing.assert_allclose(work[0], work[1], rtol=1e-14)
    turns = np.array([x[2] for x in results])
    assert sorted(zip(PROGRAMS[0], turns[0], strict=True)) == sorted(
        zip(PROGRAMS[1], turns[1], strict=True)
    )
    return dict(
        diagonal=diag.tolist(),
        turns=turns.tolist(),
        bias=bias.tolist(),
        edges=np.array(edges).tolist(),
        norms=lengths.tolist(),
        initial=initial,
        squared=squared.tolist(),
        cross=cross.tolist(),
        electric=work.tolist(),
        opening=diag @ (amp**2) - 8 * w,
        amplitudes=amp.tolist(),
        mobility=w / 8,
        shift=shift,
    )


def summary(cal, variance):
    """Independent two-turn charged readings at the two selected faces."""
    optical = np.exp(-2 * variance / K**2)
    u = 1 - optical**0.25
    mu = cal["mobility"]
    predicted = 2.5 * mu * (u[1] - u[0])
    d = np.diff(cal["diagonal"])
    attenuation = -np.expm1(-(Q**2) * variance[np.array(PROGRAMS)] / (2 * K**2))
    observed = mu * (attenuation @ d)
    recoil = mu * (1 - attenuation.mean(axis=1))
    np.testing.assert_allclose(observed, [0, predicted], atol=6e-18, rtol=0)
    np.testing.assert_allclose(recoil[0], recoil[1], atol=1e-17, rtol=0)
    return dict(
        variance=variance.tolist(),
        optical=optical.tolist(),
        prediction=predicted,
        acceleration=observed.tolist(),
        recoil=recoil.tolist(),
    )


def slope():
    """Angular derivative at the horizontal for the odd control."""
    lam, w, _, k = modes.modes()
    x = np.arange(modes.NA) * (2 * np.pi / modes.NA)
    phase = np.cos(k[:, :, 0])
    d = (phase @ np.cos(4 * x)) / (phase @ np.cos(2 * x))
    support = 2 * np.arccos((np.sqrt(9 - lam) - 1) / 2)
    b = (
        3
        * support**2
        * np.cos(support / 2)
        / (2 * np.sin(support) + 2 * np.sin(support / 2))
    )
    return w @ (2 * (4 + 2 * d) / (1 - d) * support / (np.pi * b**2))


def run():
    cal = instrument()
    light = compare.f
    # The axis (0,1) rotates to (1,0) by a 60-degree chart symmetry.
    pair = np.array([(x + y, -x) for x, y in FACES])
    radii = np.array([48, 64, 96, 120, 128, 160])
    xy = pair[None, :, :] + np.column_stack((radii, 0 * radii))[:, None, :]
    reference = json.loads((compare.HERE / "readings.json").read_text())
    mu = cal["mobility"]
    ratio = 2.5 * K * light.BETA * mu / (light.C * light.GAIN * 16 * V**4)
    coefficient = -1.25 * mu * modes.coefficient() / (2 * K**2)
    trials = {}
    for harmonic in (0, -1, 1, 2, -2):
        # Reflect the source in the horizontal line. Every site of the
        # encounter row is fixed pointwise, so it uses the same optical trace.
        coords = xy
        if harmonic == -2:
            x, y = np.moveaxis(xy, -1, 0)
            coords = np.stack((x + y, -y), axis=-1)
        mode = 2 if harmonic == -2 else harmonic
        b, _ = modes.features(coords, harmonic=mode)
        var = np.sum(b**2, axis=-1).reshape(-1, 2)
        test = reference["experiments"][str(mode)]
        rows = {}
        for r, energy in zip(radii, var, strict=True):
            rec = summary(cal, energy)
            rec["scaled"] = r**2 * rec["acceleration"][1]
            rec["radial_ratio"] = rec["scaled"] / coefficient
            if r in light.RANGES:
                lgt = test["runs"][str(r)]
                theta = lgt["slopes"]["theta"]
                rec.update(tilt=theta, delay=lgt["delay"][0], bearing=lgt["bearing"][0])
                if not harmonic:
                    rec.update(
                        from_tilt=ratio * theta,
                        relative_error=rec["acceleration"][1] / (ratio * theta) - 1,
                    )
            rows[str(r)] = rec
        trials[str(harmonic)] = rows
    gain = np.sqrt(3) * slope() / modes.coefficient()
    return dict(
        calibration=cal,
        ratio=ratio,
        coefficient=coefficient,
        angular_derivative=slope(),
        mirror_ratios=[1 + gain, 1 - gain],
        readings=trials,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    value = run()
    if args.verify:
        if not __debug__:
            raise RuntimeError("Please run with assertions enabled.")
        compare.f.verify(value, json.loads((HERE / "readings.json").read_text()))
        print("Verified the neutral four-stock comparison and optical predictions.")
    else:
        print(json.dumps(value, indent=2, allow_nan=False))
