"""Independent seam evolution and transposition controls."""

from fractions import Fraction as Q
import json
from math import cos, exp, pi, sqrt

from scipy.integrate import quad

from . import read


def test_replay():
    saved = json.loads((read.HERE / "record.json").read_bytes())
    assert read.record() == saved
    assert len(saved["bookings"]) == 46 and saved["restored_spectators"] == 11
    assert saved["opening_work"] == ["10", "11"] and saved["energy"] == "1/168"
    assert len(saved["direct"]) == 5


def test_shift_and_direct_exchange():
    r = json.loads((read.HERE / "record.json").read_bytes())
    edges = r["edges"]
    owners = {x for edge in edges for x in edge}
    a, b = r["formed"]

    def apply(steps):
        people = {x: x for x in owners}
        charge = {x: x % 17 for x in owners}
        charge[a], charge[b] = 0, -3
        field = [0] * len(edges)
        for i, j in steps:
            left, right = [i, j] if [i, j] in edges else [j, i]
            f = edges.index([left, right])
            field[f] += charge[people[right]] - charge[people[left]]
            people[i], people[j] = people[j], people[i]
        return people, field

    s = [r["formed"]]
    w = r["bookings"]
    assert apply(w) == ({x: x for x in owners}, r["drive"])
    assert apply(s + w + s) == apply(w[::-1])
    assert apply(w + s + w[::-1]) == apply(w + w + s)
    assert apply(w[:-1]) != apply(w)


def test_all_seams_and_gaussian_phase():
    r = json.loads((read.HERE / "record.json").read_bytes())
    pairs, patches, _ = read.source.source_data()
    (p,) = [
        patch
        for pair, patch in zip(pairs, patches, strict=True)
        if pair[:2] == r["faces"]
    ]
    edges = list(zip(p["left"], p["right"], strict=True))
    e = list(map(Q, p["e"]))
    flux = [Q(0)] * len(p["corners"])
    # Flux = A B. Evaluate the Gaussian integral directly, with no visibility input.
    variance = 18 * 42 / (2 * sqrt(7 * 29 / 36))
    for row in r["direct"]:
        x = sum(i * j for i, j in zip(e, r["drive"])) / 3
        y = 2 * flux[0] - flux[1]
        assert x == Q(row["X"]) and y == Q(row["Y"])

        def amplitude(z):
            return (
                exp(-z * z / 2)
                * cos((float(y) + z * sqrt(variance)) / 3)
                / sqrt(2 * pi)
            )

        avg, err = quad(amplitude, -11, 11, epsabs=1e-13, epsrel=1e-13)
        assert err < 1e-12 and abs((1 - avg) / 2 - row["lower_transfer"]) < 1e-12
        for value, (left, right) in zip(e, edges, strict=True):
            flux[left] -= value / 3
            if right >= 0:
                flux[right] += value / 3
        b = [2 * z / n for z, n in zip(flux, p["corners"], strict=True)]
        for i, (left, right) in enumerate(edges):
            e[i] += b[left] - (b[right] if right >= 0 else 0)
