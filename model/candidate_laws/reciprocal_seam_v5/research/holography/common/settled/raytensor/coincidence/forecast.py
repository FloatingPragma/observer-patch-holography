"""Compare the independent angular, clock, source and area-ticket measurements."""

import json
from hashlib import sha256
from math import expm1, pi, sqrt

import numpy as np

from . import reader as m
from . import reference as ref

U = np.array([0.6, 0.8, 0])
ERR = sqrt(ref.X / (2 * m.N)) + 5e-13
ALPHA = 1 / (3 * pi)
CASES = {"sharp": "ray", "independent": "mixture", "shuffle": "shuffle"}


def countbox(x):
    return x / m.N + ERR * np.arange(-1, 2)


def aperture(row, s2, method):
    if method == "angle":
        return countbox(sum(row[method]["signs"]))
    if method == "single":
        return countbox(row[method])
    rate = countbox(row[method]["hit"])
    # Report half the squared relative lapse. The independent-gate
    # control is evaluated using exactly the same vacuum comparison.
    if method == "two_gates":
        return 4 * rate**2 / s2
    return 2 * rate**2 / s2


def finite(banks, y, gain, method):
    a, b = [aperture(z, 1 - y @ y, method) for z in banks]
    return (a - b[::-1]) * 18 / gain**2


def direct(banks, y, gain):
    a, b = [m.N / z["clock"]["pairs"] for z in banks]
    return float(36 * (a - b) * (a + b) / (gain**2 * (1 - y @ y)))


def costbox(cost):
    """Invert one exponential bound on each side for the mean tick rate."""
    lo, hi = -(2.0**-29), 2.0**-29

    def edge(t):
        a = expm1(t)
        y = expm1((t * cost - ref.X) / m.N)
        return sqrt((a + (a / y) ** 2) / (1 + a))

    return np.array([edge(lo) - 1e-12, m.N / cost, edge(hi) + 1e-12])


def duration(banks, y, gain):
    a, b = [costbox(z["clock"]["pairs"]) for z in banks]
    return 36 * (a**2 - b[::-1] ** 2) / (gain**2 * (1 - y @ y))


def solve(rows):
    decoder, test = m.panel.decoder()
    weights = test @ decoder
    return [
        float(weights @ rows[:10, 1]),
        float(abs(weights) @ np.max(abs(rows[:10] - rows[:10, 1:2]), axis=1)),
    ]


def interval(v):
    return [float(v[1]), float(max(v[1] - v[0], v[2] - v[1]))]


def load(name):
    return json.loads((m.ROOT / name).read_text())


def dwell_moment(tape):
    # Disagreement has priority. Only censored cycles can add another hit.
    d = tape["dwell"]
    lo, _, hi = ref.interval(d)
    p = sum(row[1] for row in d["dyadic"]) / ref.N
    tail = float(3 * ref.coefficients(ref.M)[-1] / (ref.M + 1.5))
    e = sqrt(ref.X / (2 * ref.N)) + 1.0e-10
    return [1 - 2 * hi * (p + e + tail), 1 - 2 * lo * (p - e)]


def read():
    old = load("../matter/equal.json")
    mask = load("../matter/mask.json")
    data = load("marks.json")
    refdata = load("reference.json")
    for item in old, mask, data, refdata:
        assert item["manifest"] == ref.SHA
    assert (
        data["reference"]
        == sha256((m.ROOT / "reference.json").read_bytes()).hexdigest()
    )
    assert data["gain"] == old["gain"] == str(m.equal.D)
    assert data["bank"] == m.N
    gain = float(m.equal.D)
    output = {"rate": ref.interval(refdata["dwell"]), "centre": {}, "rest": []}
    for case, series in data["centre"].items():
        earlier = mask[CASES[case]]
        row = {"ticket": earlier["normal"][-1]}
        if case in old["banks"]:
            row["source"] = old["banks"][case]["withheld"]
        for method in ("angle", "clock"):
            est = (
                np.array([finite(b, np.zeros(3), gain, method) for b in series])
                * 126
                * pi
            )
            row[method] = {
                "ten": solve(est),
                "eleventh": interval(est[-1]),
                "all": [interval(v) for v in est],
            }
        row["direct_eleventh"] = interval(
            126 * pi * duration(series[-1], np.zeros(3), gain)
        )
        output["centre"][case] = row
    for y, banks in zip(m.APERTURES, data["rest"], strict=True):
        h = 4 * ALPHA * sqrt(1 - y @ y) * (1 / 6 - (U @ y) ** 2) / 28
        item = {"prediction": float(h), "direct": interval(duration(banks, y, 1.0))}
        for method in ("angle", "clock", "two_gates", "single"):
            item[method] = interval(finite(banks, y, 1.0, method))
        output["rest"].append(item)
    output["dwell_r2"] = dwell_moment(refdata)
    return output


if __name__ == "__main__":
    result = read()
    for row in result["centre"].values():
        for key in ("angle", "clock"):
            row[key].pop("all")
    print(json.dumps(result, indent=1))
