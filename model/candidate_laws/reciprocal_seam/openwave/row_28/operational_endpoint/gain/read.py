"""Calibrate rim gains using isolated exchanges, then test multi-exchange settings."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys

from .....electric import CHARGE_THIRDS, swap_term
from ...redistribution.local.read import PORTS, certify, survey

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "redistribution"
TARGET = HERE / "record.json"
LOCAL = "b91f1506f6410d709326a49f58e8aba1401391edb40c0ca6f7df418f26bde209"
SMALL = "9d9bcde9751769c996482c0d9f03545a752cc45a5936a097654ee0fc40a8c5ba"


def recipe(n, start):
    # Charge 0 at start and +1 next. Loop by a direct swap and
    # the opposite path's endpoint transposition. Both labels return.
    outward = [(start + i) % n for i in range(1, n)]
    return [start, *outward, *outward[-2::-1]]


def held(face):
    if face == 1:
        return [4, 1, 4, 1, 5, 1], [recipe(6, 0) + [0, 2, 4]]
    if face == 2:
        return [4, 1, 1, 4, 1, 5], [recipe(6, 3) + [0, 1, 2, 3, 2, 1, 0], [0]]
    assert face == 5
    labels = [4] * 18
    for k in (0, 1, 4, 8, 10, 15):
        labels[k] = 1
    labels[2] = labels[13] = 5
    return labels, [recipe(18, 3) + [4, 5, 4, 7, 10, 11, 10, 15]]


def currents(labels, bookings):
    """Use outward flux on each oriented edge i -> i+1."""
    stocks = list(labels)
    n = len(stocks)
    field = []
    for label in stocks:
        field.append((field[-1] if field else 0) + CHARGE_THIRDS[label])
    assert field[-1] == 0
    opening = field.copy()
    for k in bookings:
        j = (k + 1) % n
        term = swap_term(stocks[k], stocks[j], field[k])
        stocks[k], stocks[j] = term.left, term.right
        field[k] = term.flux
        assert all(
            field[i] - field[i - 1] == CHARGE_THIRDS[t] for i, t in enumerate(stocks)
        )
    return [a - b for a, b in zip(field, opening, strict=True)]


def circuit(cols, i):
    outgoing = dict(e[::s] for e, s in cols[i].items())
    n = len(cols[i])
    vertices = [min(outgoing)]
    for _ in range(n - 1):
        vertices.append(outgoing[vertices[-1]])
    assert len(set(vertices)) == n and outgoing[vertices[-1]] == vertices[0]
    edges = [tuple(sorted((a, outgoing[a]))) for a in vertices]
    sides = []
    for e in edges:
        (side,) = [j for j, row in enumerate(cols) if j != i and e in row]
        assert cols[side][e] == -cols[i][e]
        sides.append(side)
    return vertices, edges, sides


def acquisition(cols, corners, face):
    vertices, edges, sides = circuit(cols, face)
    n = len(edges)

    def trial(stocks, bookings):
        z = currents(stocks, bookings)
        electric = {e: v * cols[face][e] for e, v in zip(edges, z, strict=True)}
        # Apply the declared area-weighted c2 step to the active minus
        # parked field. The reader below receives no corner counts.
        magnetic = [
            -Q(2 * sum(s * electric.get(e, 0) for e, s in col.items()), k)
            for col, k in zip(cols, corners, strict=True)
        ]
        after = [
            v
            + cols[face][e]
            * sum(col.get(e, 0) * b for col, b in zip(cols, magnetic, strict=True))
            / 3
            for v, e in zip(z, edges, strict=True)
        ]
        return z, after

    calibration = []
    for j in range(n):
        labels = [4, 1, 1, 1, 5] + [4] * (n - 5)
        z, after = trial(labels[-j:] + labels[:-j], [j])
        assert z == [int(k == j) for k in range(n)]
        calibration.append(after)
    a, b = calibrate(sides, calibration)
    prediction = sum(b.values()) / (a + sum(b.values()))
    labels, words = held(face)
    arms = [trial(labels, word) for word in words]
    z, r = [
        list(map(sum, zip(*group, strict=True))) for group in zip(*arms, strict=True)
    ]
    cost = 9 * sum(v * (v - w) for v, w in zip(z, r, strict=True))
    assert all(
        sum(z[j] for j, k in enumerate(sides) if k == i) == t for i, t in b.items()
    )
    assert sum(z) ** 2 / (a * cost) == prediction
    assert r == [sum(z[j] * calibration[j][k] for j in range(n)) for k in range(n)]
    assert a == Q(corners[face], 6) and all(v == Q(corners[j], 6) for j, v in b.items())
    return dict(
        face=face,
        vertices=vertices,
        sides=sides,
        unit_returns=calibration,
        measured_weight=a,
        neighbour_weights=sorted(b.items()),
        predicted_squared=prediction,
        stocks=labels,
        bookings=words,
        arms=arms,
        combined=z,
        cost=cost,
        observed_squared=sum(z) ** 2 / (a * cost),
    )


def calibrate(sides, returns):
    # Each row corresponds to a calibrated single-edge write.
    m = [
        [9 * (int(i == j) - v) for j, v in enumerate(row)]
        for i, row in enumerate(returns)
    ]
    (base,) = set(
        m[i][j] for i, p in enumerate(sides) for j, q in enumerate(sides) if p != q
    )
    a = 1 / base
    b = {s: 1 / (m[i][i] - base) for i, s in enumerate(sides)}
    assert a > 0 and min(b.values()) > 0
    assert all(
        m[i][j] == base + (1 / b[p] if p == q else 0)
        for i, p in enumerate(sides)
        for j, q in enumerate(sides)
    )
    return a, b


def spectrum(g, r, a, j):
    moment = 9 * (g - r)
    assert moment * j > g * g
    return dict(
        G=g,
        M=moment,
        rim_squared=g * g / (a * moment),
        q_squared=j / a,
        harmonic_squared=g / j,
        relative_spread=moment * j / g**2 - 1,
    )


def load(path, pin):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == pin
    return json.loads(raw)


def run():
    local = load(OLD / "local/record.json", LOCAL)
    small = load(OLD / "record.json", SMALL)
    pin = local["inputs_sha256"]["quantum_words/ports.json"]
    data = load(PORTS, pin)
    assert local["manifests_sha256"] == data["manifests"]
    cols, corners, _ = survey.restore()
    indices = [x["face"] for x in local["columns"]]
    certify(dict(data["rows"]), cols, corners, indices)
    lower = sum(Q(corners[i], 6) for i in indices)
    trials = []
    for k, i in enumerate(local["front"]):
        trial = acquisition(cols, corners, i)
        assert set(trial["sides"]) <= set(indices)
        a = trial["measured_weight"]
        g = Q(local["launch"][k][k])
        r = Q(local["first_return"][k][k])
        assert g == len(trial["vertices"]) and r == sum(map(sum, trial["unit_returns"]))
        bounds = spectrum(g, r, a, a * (1 - a / lower))
        assert bounds["rim_squared"] < trial["observed_squared"] < bounds["q_squared"]
        bounds["harmonic_squared_upper"] = bounds.pop("harmonic_squared")
        bounds["relative_spread_lower"] = bounds.pop("relative_spread")
        bounds["q_squared_lower"] = bounds.pop("q_squared")
        trial["spectral_bounds"] = bounds
        trials.append(trial)
    complete = []
    for k, p in enumerate(small["launches"]):
        g, r = [Q(x[k]) for x in p["first_two"]]
        a = Q(small["inferred"][k])
        j = Q(small["response"][k][k])
        complete.append(dict(face=p["face"], a=a, J=j, **spectrum(g, r, a, j)))
    return dict(
        release=local["release"],
        manifests=local["manifests_sha256"],
        survey=pin,
        local_receipt=LOCAL,
        small_receipt=SMALL,
        small_manifest=small["manifest"],
        minimum_weight=lower,
        level202=trials,
        level2=complete,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    out = json.dumps(run(), indent=2, default=str) + "\n"
    if sys.argv[1:] == ["--write"]:
        TARGET.write_text(out)
    else:
        assert TARGET.read_text() == out
