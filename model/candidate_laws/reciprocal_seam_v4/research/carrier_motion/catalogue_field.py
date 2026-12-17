"""Which part of a catalogued response is in the free surface field?

Use the impulse response of the ten-face scalar with fixed boundary. Only
the independent check reads the previously published electric replay.
"""

import json
from itertools import pairwise

import sympy as sp

from .registration import HERE, digest

SOURCE = HERE / "field_footprints.json"
MANIFEST = HERE.parents[1] / "openwave/slice202/receipts/level202-r13952/manifest.json"


def incidence(cycles):
    paths = [list(pairwise(face + [face[0]])) for face in cycles]
    edges = sorted({tuple(sorted(e)) for p in paths for e in p})
    c = sp.zeros(len(edges), len(paths))

    def index(pair):
        key = tuple(sorted(pair))
        return edges.index(key), 1 if tuple(pair) == key else -1

    for j, path in enumerate(paths):
        assert len(path) == 6
        for pair in path:
            k, sign = index(pair)
            c[k, j] = sign
    return c, index


def predict(cycles, source, receiver, charge):
    C, index = incidence(cycles)
    s, u = index(source)
    r, v = index(receiver)
    assert s != r
    a, b = u * C[s, :].T, v * C[r, :].T
    K = C.T * C
    assert K.is_positive_definite and (36 * sp.eye(10) - K).is_positive_definite
    h = sp.Rational(1, 3)
    # Derivative of a later reading with respect to a kick to the
    # canonical momenta. No electric trajectory enters this calculation.
    q = sp.zeros(K.rows, 1)
    p = a
    response = []
    forecast = []
    total = 0
    for _ in range(12):
        p = p - h * K * q
        q = q + h * p
        g = b.dot(q)
        response.append(str(g))
        total -= charge * h * g
        forecast.append(str(total))
    # Compare a charge-free transverse launch to the single written link.
    x = K.inv() * a * charge
    transverse = C * x
    fixed = sp.zeros(C.rows, 1)
    fixed[s] = u * charge
    fixed -= transverse
    assert C.T * fixed == sp.zeros(K.rows, 1)
    assert fixed[r] + transverse[r] == 0
    modes = []
    y = charge * a
    for _ in range(10):
        modes.append(b.dot(y))
        y = K * y
    # In a separate reference experiment compare the two scalar squares
    # after adding either sign of the same calibrated receiver offset.
    # Keep the odd carrier information separate from the even moments.
    x0 = x.copy()
    b0 = sp.zeros(K.rows, 1)
    offset = sp.Rational(1, 4)
    assert b.dot(b) == 2

    def signed(q):
        diff = (q + offset * sp.ones(10, 1)).applyfunc(lambda z: z**2) - (
            q - offset * sp.ones(10, 1)
        ).applyfunc(lambda z: z**2)
        return b.dot(diff) / (4 * offset)

    recovered = []
    for _ in range(12):
        b0 -= h * K * x
        x += h * b0
        assert all(y**2 == (-y) ** 2 and y**4 == (-y) ** 4 for y in x)
        assert signed(-x) == -signed(x)
        recovered.append(str(signed(x) - signed(x0)))
    assert recovered == forecast
    return {
        "referenced_squares_thirds": recovered,
        "commutator_over_i_action": response,
        "prediction_thirds": forecast,
        "initial_transverse_at_receiver": str(v * transverse[r]),
        "initial_fixed_at_receiver": str(v * fixed[r]),
        "transverse_norm_squared": str(transverse.dot(transverse)),
        "indefinitely_silent": all(m == 0 for m in modes),
    }


def make():
    data = json.loads(SOURCE.read_bytes())
    assert digest(MANIFEST) == data["manifest_sha256"]
    results = []
    for case in data["cases"]:
        pred = predict(
            case["faces"], case["launch"], case["receiver"], case["charge_thirds"]
        )
        assert pred["prediction_thirds"] == case["replay_thirds"]
        results.append(
            {
                "case": case["label"],
                "launch": case["launch"],
                "receiver": case["receiver"],
                **pred,
            }
        )
    return {
        "scope": "Surface response with the ten-face boundary held fixed. Canonical commutators require the declared quantization.",
        "manifest_sha256": data["manifest_sha256"],
        "registration": digest(SOURCE),
        "comparisons": results,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
