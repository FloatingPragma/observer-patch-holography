"""A finite two-polarization test using rim returns on the 188-face camera."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
from math import comb
import numpy as np
import sympy as sp

from direction import (
    SOURCE,
    load_chart,
    prepare_arms,
    signed_incidence,
    need,
    launch,
    field,
    APERTURE_SHA256,
)

# Signed millionths. Design scan described in DELAY_PAIR.md.
TAPS = {
    10: -56020,
    11: -82700,
    15: 26767,
    25: 14066,
    29: -44339,
    34: 2113,
    44: 31840,
    54: 4138,
    59: -32170,
    69: -22377,
    74: 6272,
    78: -12439,
    87: -18221,
    100: 17078,
    105: -15347,
    115: -24908,
    120: 13975,
    130: 42968,
    135: -4492,
    140: 29532,
    144: -2160,
    149: 48746,
    154: -9477,
    163: -83499,
    173: -40384,
    177: 49251,
    178: 27848,
    183: -27977,
    188: 122322,
    191: 53939,
    192: 32635,
}
N = max(TAPS)
D = 10**6


def camera():
    chart, edges, faces, source = load_chart()
    raw = (field.MOUNT / chart["run"] / "manifest.json").read_bytes()
    need(
        sha256(raw).hexdigest() == chart["manifest_sha256"]
        and json.loads(raw)["release"] == field.RELEASE,
        "Release",
    )
    birth = next(g for g in chart["gateways"] if tuple(g[:2]) == SOURCE)
    arms, info = prepare_arms(edges, faces, birth, source)
    inc = signed_incidence(faces)
    C = np.array(
        [[dict(inc.get(e, [])).get(i, 0) for i in range(len(faces))] for e in edges],
        dtype=int,
    )
    initial = np.array([[int(a.read(*e)) for e in edges] for a in arms])
    J = 3 * C[:, source]
    need(
        len(faces) == 188
        and source == 67
        and np.array_equal(initial[1] - initial[0], J)
        and np.array_equal(initial[0] - initial[2], J),
        "Launch",
    )
    K = C.T @ C
    need(J @ J == 54 and sum(abs(x) for x in TAPS.values()) == D, "Scale")
    return chart, edges, faces, source, info, C, K, initial[0], J


def check_roots(K):
    # Floating-point guesses only locate proposed brackets. For each
    # square-free factor, exact sign changes exhaust its degree.
    poly = sp.Matrix(K).charpoly().as_poly()
    scale = 10**10
    centres = sorted(set(round(x * scale) for x in np.linalg.eigvalsh(K)))
    need(
        0 < centres[0] and centres[-1] < 36 * scale and min(np.diff(centres)) > 2,
        "Brackets",
    )

    def sign(coeff, x):
        h = 0
        for i, c in enumerate(coeff):
            h = h * x + c * scale**i
        return (h > 0) - (h < 0)

    factors = []
    for p, m in poly.sqf_list()[1]:
        coeff = list(map(int, p.all_coeffs()))
        roots = [x for x in centres if sign(coeff, x - 1) * sign(coeff, x + 1) == -1]
        need(len(roots) == p.degree(), "Root count")
        factors.extend((x, int(m)) for x in roots)
    need(
        sum(m for x, m in factors) == len(K)
        and len(set(x for x, m in factors)) == len(factors),
        "Dimension",
    )
    return sorted(factors), scale


def bounds(K):
    roots, scale = check_roots(K)
    need(10 * (roots[0][0] - 1) > 11 * scale and roots[-1][0] + 1 < 9 * scale, "Band")
    # Outward error bounds via |T_n'| <= n^2 and a floor per recurrence.
    # Each local error propagates by U_j with |U_j| <= j+1.
    fixed = 10**16
    rows = []
    for x, multiplicity in roots:
        u, v = fixed, (18 * scale - x) * fixed // (18 * scale)
        score = 0
        for n in range(1, N + 1):
            score += TAPS.get(n, 0) * v
            u, v = v, 2 * (18 * scale - x) * v // (18 * scale) - u
        error = Q(N**2, 18 * scale) + Q(N * (N + 1), 2 * fixed)
        rows.extend([(Q(score, D * fixed) + error, x)] * multiplicity)
    rows.sort(reverse=True)
    need(
        rows[0][1] != rows[1][1] and rows[1][0] < Q(107231, 10**6),
        "Second response ceiling",
    )
    return dict(
        roots=len(roots),
        dimension=len(rows),
        exceptional_k=rows[0][1] / scale,
        radius=1 / scale,
        rounding_and_bracket_error=float(error),
        second_upper=float(rows[1][0]),
    )


def packet(K, j, weighted):
    """Occupation weighting. Bound the positive inverse frequency polynomial."""
    R = 324 * np.eye(len(K), dtype=object) - 36 * K + K @ K
    v = K[j].astype(object)
    a = b = Q(0)
    for n in range(160):
        factor = Q(comb(2 * n, n), 6 * 1296**n)
        a += factor * int(v @ weighted) / (2 * 9**N * D)
        b += factor * int(v[j])
        v = R @ v
    error = 9 * Q(8, 9) ** 160
    low, high = (a - error) / (b + error), (a + error) / b
    need(b > 0 and Q(112297, 10**6) < low <= high < Q(112299, 10**6), "Occupation")
    return [float(low), float(high)]


def run():
    chart, edges, faces, j, info, C, K, initial, J = camera()
    ceiling = bounds(K)
    digest, bank = launch(
        field.COLLIDER, edges, faces, initial, dict(parked=0 * J, forward=J), N
    )
    # Independent face recurrence of the even part of the return.
    indices = np.flatnonzero(J)
    y = bank["forward"][:, indices] - bank["parked"][:, indices]
    rims = y @ J[indices]
    need(rims[0] == 54, "Reference")
    prev = np.eye(len(K), dtype=object)[:, j]
    step = 18 * np.eye(len(K), dtype=object) - K
    now = step @ prev
    total = Q(0)
    readings = {}
    weighted = np.zeros(len(K), dtype=object)
    for t in range(1, N + 1):
        r = Q(int(rims[t] + 9 * rims[t - 1]), 108 * 9**t)
        need(r == Q(int(K[j] @ now), 12 * 9**t), "Rim recurrence")
        if t in TAPS:
            total += TAPS[t] * r / D
            readings[t] = str(r)
            weighted += TAPS[t] * 9 ** (N - t) * now
        prev, now = now, step @ now - (162 if t == 1 else 81) * prev
    need(total > Q(111327, 10**6), "Reading")
    # A second identical independent channel doubles the multiplicity of
    # every response and passes the compression test.
    return dict(
        run=chart["run"],
        release=field.RELEASE,
        manifest=chart["manifest_sha256"],
        camera=APERTURE_SHA256,
        engine=digest,
        source=j,
        route=info["positive_route"],
        taps=TAPS,
        returns=readings,
        score=str(total),
        decimal=float(total),
        bounds=ceiling,
        occupation_interval=packet(K, j, weighted),
    )


if __name__ == "__main__":
    import sys

    path = Path(__file__).with_suffix(".json")
    result = json.dumps(run(), indent=2) + "\n"
    if "--write" in sys.argv:
        path.write_text(result)
    else:
        need(path.read_text() == result, "Receipt")
