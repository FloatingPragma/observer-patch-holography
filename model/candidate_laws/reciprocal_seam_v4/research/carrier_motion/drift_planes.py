"""A lower bound for every coupling of separately observed position records.

The four questions refer to separate unmarked releases. The bound does
not assert that the five records were made on one copy.
"""

import json
from itertools import combinations, product
from math import sqrt

import numpy as np
from flint import acb_mat, arb, arb_mat, ctx
from scipy.linalg import expm

from . import drift_blind as m
from . import drift_signal as r

SITES = ["".join("ABCDE"[i] for i in key) for key in m.PAIRS]
GROUPS = {2: ("AE", "BE"), 11: ("BD",), 12: ("AB", "CD", "CE"), 14: ("AC", "AD", "DE")}
START = SITES.index("BC")


def columns(ordered, group):
    return [
        i
        for i, word in enumerate(ordered)
        if "".join(sorted("ABCDE"[n] for n in word)) in group
    ]


def triples(coords, e):
    # A plane may change from path to path. Every three different
    # groups with the initial BC position still determine a tetrahedron.
    records = []
    for selected in combinations(GROUPS.values(), 3):
        for keys in product(*selected):
            matrix = coords[[SITES.index(x) for x in keys]] - coords[START]
            sv = np.linalg.svd(matrix, compute_uv=False)
            low = sv[-1] - 2 * sqrt(3) * e
            assert low > 0
            records.append((float(low), keys, float(abs(np.linalg.det(matrix)))))
    minimum, triple, _ = min(records)
    return {
        "checked": len(records),
        "minimum_singular": minimum,
        "tightest": triple,
        "plane_half_width": minimum / (2 * sqrt(3)),
    }


def geometry():
    material = m.b.track.pilot_frame()
    results = [triples(material, 1e-11)]
    with np.load(m.t.FILE, allow_pickle=False) as tape:
        for k, q in enumerate(m.panels(tape)):
            # Use the incidence maps already tested on the electric histograms.
            ids = m.lift(tuple(range(5)) if not k else tuple(range(4, -1, -1)))
            results.append(triples(q["xyz"][ids], q["radius"]))
    return results


def op(step, indices):
    R = acb_mat([step[i] for i in indices])
    return R.conjugate().transpose() * R


def endpoint(steps, record, home, tag):
    freq = (
        np.array(next(a["colour"][:144] for a in record["records"] if a["tag"] == tag))
        / 2**48
    )
    assert len(freq) == 144 and freq[0] == 1
    origin = columns(r.ORD, ("BC",))
    targets = [op(steps[n], columns(r.ORD, g)) for n, g in GROUPS.items()]
    S = sum(targets[1:], targets[0])
    keep = [j for j, word in enumerate(r.ORD) if home not in word]
    meter = op(steps[2], keep)
    # Short route. Use only the measured support BC and one frequency.
    # The 2x2 lower bound allows every relative phase and any mixture.
    weight, base = (23, 7349) if home == 0 else (14, 6429)
    g = S + weight * meter
    u, v = origin
    a = g[u, u].real - arb(base) / 1000
    b = g[v, v].real - arb(base) / 1000
    minor = a * b - abs(g[u, v]) ** 2
    assert a > 0 and b > 0 and minor > 0
    one = (base / 1000 - weight * (float(freq[2]) + 2.1e-7) - 2) / 2
    # Full comparison. Incorporate the possible failure to start at BC.
    # No assumption of a known first weak placement or order.
    target = r.feature(S + 2 * op(steps[0], origin))
    inputs = [r.effect([step[i] for i in keep]) for step in steps]
    ix = keep + [
        i
        for n, (j, k) in enumerate(combinations(range(20), 2))
        if j in keep and k in keep
        for i in (20 + 2 * n, 21 + 2 * n)
    ]
    inverse = arb_mat([[row[i] for i in ix] for row in inputs]).inv()
    alpha = arb_mat([[target[i] for i in ix]]) * inverse
    diff = (alpha * arb_mat(inputs) - arb_mat([target])).tolist()[0]
    leakage = (sum(d * d for d in diff[:20]) + 2 * sum(d * d for d in diff[20:])).sqrt()
    cost = sum(abs(s) for s in alpha.tolist()[0])
    expected = (alpha * arb_mat([[float(f)] for f in freq]))[0, 0]
    err = cost * arb("2.1e-7") + leakage * arb("4.6e-6")
    low = (expected - err - 4) / 2
    assert low > arb("0.22") and expected.rad() < arb("1e-15")
    return {
        "site": "ABCDE"[home],
        "cycle_two_colour": float(freq[2]),
        "coefficient": weight,
        "lower_constant": base / 1000,
        "two_by_two_minor": float(minor),
        "lower_bound_given_BC": one,
        "full_score": float(expected),
        "coefficient_sum": float(cost),
        "residual_bound": float(leakage),
        "score_allowance": float(err.upper()),
        "lower_bound_full": float(low.lower()),
    }


def direct(src):
    # Evolve the registered strict launch, retaining all phases until
    # a single terminal reading. All outcomes count on separate copies.
    sector, words, _, odd, _ = r.born.release(src)
    even = abs(odd)
    u = np.eye(len(words), dtype=complex)
    for layer in sector.layers:
        u = expm(-1j * sector._generator(layer)) @ u
    order = np.stack([np.argmax(words == i, axis=1) for i in (4, 5)], axis=-1)
    z = np.stack((odd, even), axis=1)
    result = []
    for n in range(1, max(GROUPS) + 1):
        z = u @ z
        if n in GROUPS:
            result.append((abs(z[columns(order, GROUPS[n])]) ** 2).sum(0))
    counts = np.array(result)
    # Directed signal and control. Eigenvalues and even/odd probabilities
    # are distinct questions.
    actual = counts.sum(0)
    assert actual[0] > 2.44 and actual[1] < 2
    return {
        "probabilities_odd_even": counts.tolist(),
        "totals": actual.tolist(),
        "registered_minimum_fraction": float((actual[0] - 2) / 2),
    }


# A sparse coupling found by a linear program. Check the fixed support
# directly, with no dependence on the optimizer or its rounding.
SUPPORT = [
    "0500",
    "0771",
    "0779",
    "1181",
    "2511",
    "2522",
    "2541",
    "2551",
    "2772",
    "3077",
    "3111",
    "3222",
    "3242",
    "3342",
    "3399",
    "3470",
    "3535",
    "3554",
    "3582",
    "3707",
    "3770",
    "3773",
    "3777",
    "3999",
    "4522",
    "4585",
    "5585",
    "6566",
    "6661",
    "6686",
    "6770",
    "7575",
    "8584",
    "8585",
    "8588",
    "9599",
    "9889",
]


def sharp(steps):
    # Nine probabilities at each delay plus normalization are independent.
    paths = np.array([[int(i) for i in key] for key in SUPPORT])
    coeff = np.eye(10, dtype=int)[paths][:, :, :9].reshape(37, 36)
    design = arb_mat(np.column_stack([np.ones(37, dtype=int), coeff]).T.tolist())
    a, b = columns(r.ORD, ("BC",))
    rhs = [arb(1)]
    for n in GROUPS:
        for key in SITES[:-1]:
            p = sum(
                abs(steps[n][k][a] - steps[n][k][b]) ** 2 / 2
                for k in columns(r.ORD, (key,))
            )
            rhs.append(p)
    sol = (design.inv() * arb_mat([[y] for y in rhs])).tolist()
    assert all(v[0] > arb("0.00013") for v in sol)
    for key, row in zip(SUPPORT, paths, strict=True):
        # AB,BC,CD collinear. AC,AD,BC,BD share a vertical plane.
        distinct = {SITES[j] for j in row} - {"BC"}
        planar = (
            len(distinct) <= 2
            or distinct <= {"AC", "BD", "AD"}
            or len(distinct - {"AB", "CD"}) <= 1
        )
        hits = sum(SITES[j] in g for j, g in zip(row, GROUPS.values(), strict=True))
        assert (planar and hits == 2) if key != "3582" else (not planar and hits == 4)
    fraction = sol[SUPPORT.index("3582")][0]
    assert fraction > arb("0.2227636573649") and fraction < arb("0.2227636573651")
    return {
        "basis": SITES,
        "delays": list(GROUPS),
        "only_nonplanar": "3582",
        "exact_odd_law_fraction": float(fraction),
        "weights": {k: float(val[0]) for k, val in zip(SUPPORT, sol, strict=True)},
    }


def run():
    source, trials, local = r.panels()
    with ctx.workprec(192):
        steps = r.series(r.transfer(trials["schedule"]))
        coupling = sharp(steps)
        panels = [
            endpoint(steps, p, h, local["reference_tag"])
            for h, p in zip((0, 4), local["panels"], strict=True)
        ]
    return {
        "source": {
            key: source[key]
            for key in ("release", "run", "manifest_sha256", "guide", "seed")
        },
        "endpoint_sha256": r.digest(r.LOCAL),
        "interpretation": "Any joint assignment compatible with these separate unmarked terminal probabilities, in the calibrated centre and half-separation chart.",
        "groups": GROUPS,
        "geometry_material_A_E": geometry(),
        "homes": panels,
        "direct": direct(source),
        "coupling": coupling,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
