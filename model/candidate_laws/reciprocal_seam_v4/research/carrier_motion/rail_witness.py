"""Distinguish a prescribed spherical history from an adjustable launch at a single receiver."""

import json
from itertools import combinations

import sympy as sy

from .rail_caps import PRIME
from .rail_incoming import ACTIVE, HERE, decode, digest, encode, inv, pilot, read


def tables():
    cap = read("rail_caps")
    p = decode(cap["static_projection"])
    k = [decode(v) for v in cap["responses"][1:]]
    k += [
        decode(read("rail_layers")["eighth_direct"]),
        decode(read("rail_ninth")["ninth_direct"]),
    ]
    blocks = [sy.Matrix.vstack(*(m[j, list(ACTIVE)] for m in k)) for j in range(14)]
    return cap["instruments"], blocks, p


def residue(A):
    if A.rows != A.cols:
        raise ValueError("minor must be square")
    d = A.to_DM().det()
    v = sy.Rational(d)
    return int(v.p) * pow(int(v.q), -1, PRIME) % PRIME


def pilot_space():
    # Nine field visits, centre five. Even profiles and their first two derivatives.
    Y = sy.Matrix([pilot(j)[:3] for j in range(-4, 5)])
    D = sy.Matrix.hstack(*Y.T.nullspace()).T
    assert D.shape == (6, 9) and (D * Y).is_zero_matrix
    return Y, D


def sharp_checks(names, T, P):
    data = read("rail_profiles")
    series = [decode(data["increments"][str(j)]) for j in range(1, 10)]
    obs = [sy.Matrix.vstack(*(P[:, i].T * Y for Y in series)) for i in range(14)]
    inferred = [inv(A) * Y for A, Y in zip(T, obs, strict=True)]
    for v in inferred:
        assert v[:, :3] == inferred[0][:, :3]
    assert (
        inferred[0][:, 0] == 4 * P[:, 3] / 54 and inferred[0][:, 1] == -4 * P[:, 1] / 54
    )
    assert inferred[0][:, 2] == inferred[0][:, 0] + inferred[0][:, 1]
    # The independent exterior can always be imitated at a single site.
    assert all(A * v == Y for A, v, Y in zip(T, inferred, obs, strict=True))
    duplicates = [
        (names[i], names[j])
        for i, j in combinations(range(14), 2)
        if inferred[i][:, 3] == inferred[j][:, 3]
    ]
    assert duplicates == [("BC", "CD")]
    i, j = names.index("P"), names.index("Q")
    A = T[i][:5, :].col_join(T[j][:5, :])
    Y = obs[i][:5, :].col_join(obs[j][:5, :])
    assert A[[0, 1, 2, 3, 5, 6, 7, 8], :].to_DM().rank() == 8
    assert A.to_DM().rank() == 9
    (w,) = A.T.nullspace()
    w = w / sum(map(abs, w))
    response = w.T * Y
    if response[3] < 0:
        w, response = -w, -response
    assert response[:, :3].is_zero_matrix and response[3] > sy.Rational(4245, 10**9)
    # Construct the closest admissible column for the last trial in the sup norm.
    near = Y[:, 3] - w.applyfunc(sy.sign) * response[3]
    alpha = inv(A.T * A) * A.T * near
    assert A * alpha == near and max(map(abs, A * alpha - Y[:, 3])) == response[3]
    # A sparse dual solution selected on the complete nine-visit record.
    # Its matching feasible launch certifies optimality on all 18 entries.
    all_rows = T[i].col_join(T[j])
    readings = obs[i].col_join(obs[j])
    selected = [0, 3, 5, 7, 8, 9, 12, 14, 16, 17]
    S = all_rows[selected, :]
    (g,) = S.T.nullspace()
    g = g / sum(map(abs, g))
    det = g.T * readings[selected, :]
    if det[3] < 0:
        det, g = -det, -g
    assert det[:, :3].is_zero_matrix
    fit = readings[selected, 3] - g.applyfunc(sy.sign) * det[3]
    x = inv(S.T * S) * S.T * fit
    assert S * x == fit and max(map(abs, all_rows * x - readings[:, 3])) == det[3]
    assert det[3] > 540 * response[3] and det[3] > sy.Rational(22964, 10**7)
    return {
        "all_nine": {
            "weight_visits": [1, 4, 6, 8, 9],
            "weight_indices": selected,
            "unit_l1_witness": list(map(str, g)),
            "inputs": encode(readings),
            "nearest_launch": list(map(str, x)),
            "exterior_distance": str(det[3]),
            "improvement": str(det[3] / response[3]),
        },
        "ordered_receivers": ["P", "Q"],
        "first_four_rank": 8,
        "first_five_rank": 9,
        "inputs": encode(Y),
        "unit_l1_witness": list(map(str, w)),
        "exterior_distance": str(response[3]),
        "nearest_launch": list(map(str, alpha)),
        "single_site_exterior_aliases": encode(
            sy.Matrix.hstack(*(u[:, 3] for u in inferred)).T
        ),
        "same_alias": duplicates,
    }


def make():
    names, T, P = tables()
    Y, D = pilot_space()
    pilots = read("rail_incoming")
    opening = []
    for entry in pilots["charts"].values():
        v = sy.Matrix(
            list(map(sy.Rational, entry["quadrupole_visits_minus_two_through_two"]))
        )
        c = inv(Y[3:6, :]) * v[1:4, :]
        assert Y[2:7, :] * c == v
        opening.append(Y * c)
    target = sy.Matrix.hstack(*opening)
    witnesses = []
    tests = []
    for j, A in enumerate(T):
        det = residue(A)
        assert det
        fitted = inv(A) * target
        assert A * fitted == target
        witnesses.append(
            {
                "receiver": names[j],
                "determinant_residue": det,
                "flat_and_curved_weights": encode(fitted),
            }
        )
        k = D * A
        assert k.to_DM().rank() == 6
        # Check all single-link launches, including the five dependent controls.
        assert all(any(k * P[:, i]) for i in range(14))
        tests.append(k)
    cert = []
    for i, j in combinations(range(14), 2):
        Z = tests[i].col_join(tests[j])
        rows = list(Z.T.to_DM().rref()[1])
        if len(rows) == 9:
            det = residue(Z[rows, :])
            assert det
        else:
            assert (
                (names[i], names[j]) == ("BC", "CD") and T[i] == T[j] and len(rows) == 6
            )
            det = None
        cert.append({"pair": [names[i], names[j]], "rows": rows, "residue": det})
    assert sum(t["residue"] is not None for t in cert) == 90
    return {
        "scope": "2a to 2b. Same fixed initial input on both receivers, linear response and matched visits. No time shaping or changes of the launch between readings. Spherical pilot centred at five with no outgoing overlap.",
        "source": pilots["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in (
                "rail_caps.json",
                "rail_layers.json",
                "rail_ninth.json",
                "rail_profiles.json",
                "rail_incoming.json",
            )
        },
        "modulus": PRIME,
        "annihilator": encode(D),
        "targets": encode(target),
        "individual": witnesses,
        "joint_minors": cert,
        "sharp": sharp_checks(names, T, P),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
