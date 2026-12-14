"""A four-setting, one-receiver action comparison for a charged contact."""

from hashlib import sha256
from itertools import product
import json
from math import cos, hypot, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from . import charged_words as words

OUT = Path(__file__).with_suffix(".json")
G = pi / 4
NU = log(2) / (4 * log(3))
MENU = ((0, 0), (1, -1), (2, 0), (3, 1))
X = np.array([[0, 1], [1, 0]])
Z = np.diag([1, -1])
EYE = np.eye(2)
LEFT = (EYE + Z) / 2


def rule(d):
    """Use fields and the prescribed contact and pulse, without any entropies from the trials."""
    w = hypot(G, d)
    cols = []
    for n, sign in MENU:
        a = 2 * d * G * (sin(n * w) / w) ** 2
        b = G * sin(2 * n * w) / w
        c = 1 - 2 * (G * sin(n * w) / w) ** 2
        u = (2 + cos(sign * pi / 6)) / 3
        v = sin(sign * pi / 6) / 3
        cols.append((-u * a + v * b, -u * b - v * a, c, 1))
    return np.linalg.solve(np.transpose(cols), [-NU, 0, NU * d / G, 1])


def ports():
    """All native icosahedral vertices. p is the colour projector in the aligned chart."""
    phi = (1 + sqrt(5)) / 2
    eye = np.eye(3)
    for j, r, s in product(range(3), (-1, 1), (-1, 1)):
        v = np.roll([0, r, phi * s], j) / sqrt(1 + phi**2)
        cross = np.cross(v, eye).T
        yield (eye - np.outer(v, v) - 1j * cross) / 2


def analysers(link, common=False):
    """Six-dimensional effects for seeing a colour on the higher-price end."""
    out = []
    for n, sign in MENU:
        turn = np.column_stack([link.evolve(n, x) for x in EYE])
        free = np.kron(np.eye(3), turn.conj().T @ LEFT @ turn)
        hits = []
        for p in ports():
            gen = np.kron(p, EYE if common else LEFT)
            pulse = np.eye(6) + np.expm1(1j * sign * pi / 6) * gen
            hits.append(pulse.conj().T @ free @ pulse)
        out.append(np.mean(hits, axis=0))
    return np.array(out)


def panel(row, other_row):
    first, _ = row["oriented_link"]
    a, b = row["fields"]
    d = (a * a - b * b) / 216
    mu = G + (a * a + b * b) / 216
    link = words.panel(first, a)[0]
    weights = rule(d)
    effects = analysers(link)
    expected = np.kron(np.eye(3), EYE / 2 + NU * (d * Z - G * X) / (2 * G))
    assert min(weights) > 0 and abs(sum(weights) - 1) < 1e-14
    assert np.linalg.norm(np.einsum("i,ijk->jk", weights, effects) - expected) < 1e-12
    common = analysers(link, common=True)
    lo, hi = sorted(other_row["fields"])
    other = rule((hi * hi - lo * lo) / 216)
    cases = {}
    for key, phase in (("plus", 1), ("minus", -1), ("quadrature", 1j)):
        v = np.array([sqrt(3), phase]) / 2
        trial = np.kron(np.eye(3) / 3, np.outer(v, v.conj()))
        hits = np.einsum("ijk,kj->i", effects, trial).real
        blind = np.einsum("ijk,kj->i", common, trial).real
        action = mu + (weights @ hits - 0.5) * 2 * G / NU
        assert abs(action - row["records"][key]["action"] / words.UNIT) < 1e-12
        cases[key] = dict(
            colour_hits=words.pack(hits),
            pooled=words.pack(weights @ hits),
            inferred_action=words.pack(action),
            common_pulse=words.pack(weights @ blind),
            swapped_weights=words.pack(other @ hits),
        )
    return dict(first=first, weights=words.pack(weights), cases=cases)


def read():
    raw = words.OUT.read_bytes()
    data = json.loads(raw)
    assert data["chart"] == words.relays.preparation(4)
    one, two = data["separate_releases"]
    return dict(
        chart=data["chart"],
        prior_sha256=sha256(raw).hexdigest(),
        unit=words.UNIT,
        elapsed_and_sign=[list(k) for k in MENU],
        entropy_per_radian=words.pack(log(2) / (8 * G)),
        error_multiplier=words.pack(2 * G / NU),
        releases=[panel(one, two), panel(two, one)],
        geometric_area=None,
        coupling=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
