"""A comparison on all fixed complex profile taps on the one-positive G launch."""

import json
from math import log, sqrt

import numpy as np
from flint import acb, arb, ctx

from .rail_motion import LABELS, read
from .rail_transfer import instrument
from .registration import HERE, digest

EPS = 0.002398
ETA = 0.000232
BETA = 200
CASES = {
    "direct": ("0.563", "0", "1"),
    "slower": ("0.755", "0", "1"),
    "relative_drift": ("0.563", "0", "149"),
    "bounded_interval": ("0.563", "4", "1"),
}


def certify(probabilities, operator):
    """Prove -Im(X)+200 P*P > .02971 I by interval Schur complements."""
    n = 11
    p = [[arb(x) for x in row] for row in probabilities]
    u = [[acb(x, y) for x, y in row] for row in operator]
    a = [row[0] for row in u]
    b = [sum(x * y for x, y in zip(row, a, strict=True)) for row in u]
    J = range(n)
    X = [[b[i].conjugate() * u[i][j] * a[j] for j in J] for i in J]
    A = [
        [
            (X[j][i].conjugate() - X[i][j]) / acb(0, 2)
            + BETA * sum(row[i] * row[j] for row in p)
            - arb(".02971") * int(i == j)
            for j in J
        ]
        for i in J
    ]
    return pivots_of(A)


def pivots_of(A):
    J = range(len(A))
    pivots = []
    for i in J:
        pivot = A[i][i].real
        if not (A[i][i].imag.contains(0) and pivot > 0):
            raise ValueError("No positive certificate on this preparation")
        pivots.append(round(float(pivot), 10))
        for j in range(i + 1, len(A)):
            for k in range(i + 1, len(A)):
                A[j][k] -= A[j][i] * A[i][k] / pivot
    return pivots


def direct_pair(p, marks, first, selected):
    """Use only the observed quadratures at 7 and 8. No inferred U."""
    mu, x = marks
    X = np.empty((11, 11), complex)
    X[:, first] = (mu[1] - x).T / 2
    X[:, 0] = mu[1] - X[:, 1:].sum(1)
    W = X * (12 + 5j) / 13
    loss = 300 * (0.002398 + 0.000041) ** 2 + 1e-7
    assert loss < 0.00217
    J = range(11)
    H = [[acb(z.real, z.imag) for z in row] for row in W]
    P = [[arb(z) for z in row] for row in p]
    A = [
        [
            (H[i][j] + H[j][i].conjugate()) / 2
            - int(i == j) * (arb(mu[0, i]) + arb(mu[1, i])) * arb(".105") / 2
            + 300 * sum(row[i] * row[j] for row in P)
            - int(i == j) * arb(".00217")
            for j in J
        ]
        for i in J
    ]
    v = selected @ X @ selected
    norm = np.sqrt(np.prod(mu[:2] @ selected**2))
    measured = abs(v) / norm
    assert 0.1468 < measured < 0.1469
    return {
        "positive_pivots_rounded": pivots_of(A),
        "loss_upper": loss,
        "selected_from_P_counts": {
            "ten_launch_norm": round(float(np.linalg.norm(p @ selected)), 10),
            "pair": [round(float(z), 10) for z in [v.real, v.imag]],
            "normalized_absolute": round(float(measured), 10),
        },
    }


def check_bound(r, c, g):
    # Worst upper bounds at r_max,c_max. The note proves monotonicity.
    r, c, g = arb(r), arb(c), arb(g)

    def t(i):
        return r**i / (1 + c * r**i)

    m = t(9) - t(10)

    def ratio(i, j):
        return g * (m / (t(i) - t(j))) ** 2

    norm = sum(ratio(0, n) ** 2 for n in range(1, 11)).sqrt()
    prediction = ratio(1, 2)
    lower = arb(".02971") - arb(".000232") - BETA * (norm + arb(".002398")) ** 2
    assert lower > prediction
    return {
        "ratio_upper": float(r),
        "bounded_c_upper": float(c),
        "relative_mismatch_upper": float(g),
        "permitted_launch_vector_norm": round(float(norm), 10),
        "required_pair_lower": round(float(lower), 10),
        "permitted_pair_upper": round(float(prediction), 10),
        "exclusion_margin": round(float(lower - prediction), 10),
    }


def control(p, e):
    # Post-selected illustration. A launch aligned binary aperture has
    # prompt-normalized distance to mark n proportional to p_n^(-1/4).
    aperture = "GBDK"
    weights = [sum(row[LABELS.index(x)] for x in aperture) for row in p[2::3]]
    d = len(aperture) * e
    z = [
        ((weights[2] - d) / (weights[0] + d)) ** 0.25,
        ((weights[2] + d) / (weights[0] - d)) ** 0.25,
    ]
    late = [
        ((weights[2] - d) / (weights[1] + d)) ** 0.25,
        ((weights[2] + d) / (weights[1] - d)) ** 0.25,
    ]
    assert late[1] < 0.7691 and 0.8251 < z[0] < 0.82637 and 0.82723 < z[1]
    return {
        "aperture": aperture,
        "terminal_weights_369": weights,
        "first_fraction": (weights[2] / weights[0]) ** 0.25,
        "first_allowance": z,
        "second_fraction": (weights[2] / weights[1]) ** 0.25,
        "second_allowance": late,
    }


def make():
    names = ("rail_motion", "rail_match", "rail_transfer", "rail_clock", "rail_branch")
    m, k, t, j, b = (read(name) for name in names)
    assert t["source"] == k["source"] == b["source"]
    assert all(t["source"][name] == item for name, item in m["source"].items())
    assert t["source"]["guide"] == m["guide"]
    for rec in (m, t, k):
        for key, value in rec["inputs"].items():
            assert digest(HERE / key) == value
    assert b["inputs"]["rail_clock.json"] == digest(HERE / "rail_clock.json")
    assert (
        t["source"]["manifest_sha256"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    out = {}
    # Select one common profile on P's terminal counts only.
    # Test at P and Q on the separate calculated quadratures.
    ps = np.array(m["panels"]["P"]["probabilities"])[1:]
    h0 = np.linalg.solve(np.vstack([np.eye(11)[0], ps]), np.eye(11)[0])
    h0 = np.round(h0 / np.linalg.norm(h0), 9)
    h0 /= np.linalg.norm(h0)
    assert np.linalg.norm(ps @ h0) < 1e-8
    with ctx.workprec(128):
        assert arb(".563") ** 3 > arb(str(b["G_intervals"]["geometric_ratio"][1]))
        assert 4 * (9 * arb(".563") ** 9 + 10 * arb(".563") ** 10) < 1
        for h in ("P", "Q"):
            assert k["panels"][h + "_outward"]["timing"]["reference_indices"] == list(
                range(11)
            )
            data = m["panels"][h]
            x = t["panels"][h]
            p = data["probabilities"][1:]
            assert len(p) == 10 and all(len(v) == 11 for v in p)
            e = data["eps"]
            assert e < 0.000229 and sqrt(110) * e < EPS
            raw = read("rail_interference")
            assert sorted(raw["first_sites"]) == list(range(1, 11))
            _, ee, _, mu, flips, _ = instrument(raw["panels"][h], raw["unit"])
            assert max(ee) < 4e-10
            assert 11 * 14 * 4e-10 + 1e-9 < 1e-7
            assert (1 + x["operator_error"]) ** 4 - 1 < ETA
            direct = sum(row[0] for row in p[:4]) - 4 * e
            assert direct > 1.0074
            longest = (p[8][0] - e) ** (-0.25)
            assert longest < 1.655
            out[h] = {
                "four_G_lower": direct,
                "direct_87": direct_pair(p, (mu, flips), raw["first_sites"], h0),
                "prompt_09_upper": longest,
                "postselected_control": control(p, e),
                "matrix_error_upper": sqrt(110) * e,
                "pair_error_upper": (1 + x["operator_error"]) ** 4 - 1,
                "positive_pivots_rounded": certify(p, x["operator"]),
            }
        limits = {key: check_bound(*params) for key, params in CASES.items()}
        assert limits["direct"]["permitted_launch_vector_norm"] < 0.000041
        assert 0.563**4 < 0.101
    risk = k["failure_upper"] + 0.0005
    assert j["failure_upper"] < risk < 0.001975
    return {
        "scope": "2a to conditional 2b on the one-positive G launch. Computed sign precision and sampled terminal bins. Finite aperture test. No transfer from the separate colour paths.",
        "source": t["source"],
        "inputs": {name + ".json": digest(HERE / (name + ".json")) for name in names},
        "sampling_failure_including_match": risk,
        "selected_profile_from_P": np.round(h0, 9).tolist(),
        "panels": out,
        "bounds": limits,
        "maximum_direct_fraction_of_rate_if_common_prompt": -log(0.755) / -log(0.563),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
