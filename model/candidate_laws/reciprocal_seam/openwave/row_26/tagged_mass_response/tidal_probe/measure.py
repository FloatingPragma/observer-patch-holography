"""Three colour-blind positive-stock receivers and a two-marker radar comparison."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial, log, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from .. import measure as birth

HERE = Path(__file__).resolve().parent
# The first three receivers decode the hidden preparation. The fourth calibrates
# the common leading arrival probability for the exposure-independent contrasts.
POSITIVE = (1597150002, 1597149958, 1597149957, 1597150000)
DONOR = 1597149957
NEGATIVE = (1597149963, 1597150009)
ARMS = ("park", "1597149964", str(birth.BIRTH), "1597149966")
EXPOSURE = Q(1, 128)


def selections(word):
    positions, links = word
    # Each observer can sum its own outward flux. The archived native swaps
    # preserve Gauss charge, so this signed seam read also audits the stock tag.
    charge = defaultdict(int)
    for left, right, flux in links:
        charge[left] += flux
        charge[right] -= flux
    positive = []
    negative = []
    for i, port in enumerate(POSITIVE):
        occupied = charge[port] == 1
        assert occupied == (port in positions[:3])
        if occupied != (port == DONOR):
            positive.append(i)
    for i, port in enumerate(NEGATIVE, len(POSITIVE)):
        occupied = charge[port] == -3
        assert occupied == (port == positions[4])
        if occupied:
            negative.append(i)
    return (*positive, *negative)


def powers(acts, word, gain, degree, center):
    vectors = [{word: Q(1)}]
    for _ in range(degree):
        prior = vectors[-1]
        out = birth.propagate(acts, prior, gain)
        vectors.append(
            {
                w: z - center * prior.get(w, 0)
                for w, z in out.items()
                if z != center * prior.get(w, 0)
            }
        )
    return vectors


def fourth_orders(acts, word, gain):
    _, first, second, third = powers(acts, word, gain, 3, 0)
    c2 = [Q(0)] * 6
    c4 = [Q(0)] * 6
    for w, a in first.items():
        for i in selections(w):
            c2[i] += a * a
            c4[i] -= a * third.get(w, 0) / 3
    for w, a in second.items():
        for i in selections(w):
            c4[i] += a * a / 4
    assert c2 == [Q(1, 4), Q(1, 4), Q(1, 2), Q(1, 4), Q(1, 4), Q(1, 4)]
    return c4


def finite_ports(acts, word, energy):
    vectors = powers(acts, word, 0, 5, energy)
    even = defaultdict(Q)
    odd = defaultdict(Q)
    for k, vec in enumerate(vectors):
        quadrature = odd if k % 2 else even
        multiplier = (-1) ** (k // 2) * EXPOSURE**k / factorial(k)
        for w, value in vec.items():
            quadrature[w] += multiplier * value
    # Real H: the signed odd amplitudes carry the same common factor -i.
    components = []
    for quadrature in (even, odd):
        projected = [Q(0)] * 6
        for w, value in quadrature.items():
            for i in selections(w):
                projected[i] += value**2
        components.append(projected)
    p = [a + b for a, b in zip(*components, strict=True)]
    # Max 15 occupied bonds. H_load <= 120 and positive exchange H_ex <= 15.
    norm = max(energy, 135 - energy)
    fifth = sqrt(float(sum(v * v for v in vectors[-1].values())))
    rem_re = fifth * float(EXPOSURE**6 * norm / factorial(6))
    rem_im = fifth * float(EXPOSURE**7 * norm**2 / factorial(7))
    err = [
        rem_re * (2 * sqrt(float(a)) + rem_re)
        + rem_im * (2 * sqrt(float(b)) + rem_im)
        + 1e-16
        for a, b in zip(*components, strict=True)
    ]
    return p, err


def held(templates, errors, energies):
    # Three distinct projected gates, each on its own detector bank. Inversion
    # receives only their counts and four forward templates; keep the -e ports
    # out for an independent prediction. The weights differ from the earlier
    # charged-port test and separate the two side controls.
    weights = (Q(1, 8), Q(1, 8), Q(1, 4), Q(1, 2))
    expected = [
        sum(w * p[i] for w, p in zip(weights, templates, strict=True)) for i in range(6)
    ]
    shots = 2**56
    rng = np.random.default_rng(2026120903)
    counts = [int(rng.binomial(shots, float(p))) for p in expected]
    pmax = 4e-5
    assert (
        max(
            float(x) + max(y)
            for row, y in zip(templates, errors, strict=True)
            for x in row
        )
        < pmax
    )
    # Union Bernstein bound for all SIX binomial detectors, irrespective of
    # dependence. Allow two Taylor remainders for synthetic acquisition and
    # use of the approximate pure-arm templates in the inverse.
    z = log(2 * 6 / 0.01)
    count_error = sqrt(2 * pmax * z / shots) + 2 * z / (3 * shots)
    port_error = [count_error + 2 * max(e[i] for e in errors) for i in range(6)]
    matrix = sp.Matrix(
        [[templates[j][i] - templates[0][i] for j in range(1, 4)] for i in range(3)]
    )
    inv = matrix.inv()
    point = inv * sp.Matrix([Q(counts[i], shots) - templates[0][i] for i in range(3)])
    point = [1 - sum(point), *point]
    rows = [
        -sum((inv.row(i) for i in range(3)), sp.zeros(1, 3)),
        *(inv.row(i) for i in range(3)),
    ]
    widths = [
        sum(abs(float(c)) * e for c, e in zip(row, port_error[:3], strict=True)) + 1e-12
        for row in rows
    ]
    inferred = [
        [float(x) - e, float(x) + e] for x, e in zip(point, widths, strict=True)
    ]
    assert all(
        lo < float(w) < hi for (lo, hi), w in zip(inferred, weights, strict=True)
    )
    assert inferred[1][1] < inferred[3][0] and all(lo > 0 for lo, _ in inferred)
    de = energies[2] - energies[0]
    assert de == -33 and energies[3] == energies[1] == energies[0]
    energy_interval = [de * inferred[2][1], de * inferred[2][0]]
    checks = {}
    for i in (4, 5):
        base = templates[0][i]
        contrasts = sp.Matrix([[templates[j][i] - base for j in range(1, 4)]])
        coeff = contrasts * inv
        pred = float(
            base
            + sum(
                c * (Q(counts[j], shots) - templates[0][j]) for j, c in enumerate(coeff)
            )
        )
        radius = (
            sum(abs(float(c)) * e for c, e in zip(coeff, port_error[:3], strict=True))
            + port_error[i]
            + 1e-16
        )
        got = counts[i] / shots
        assert abs(got - pred) < radius
        checks[str(NEGATIVE[i - 4])] = dict(
            predicted_count_frequency=[pred - radius, pred + radius],
            observed_count=counts[i],
        )
    return dict(
        action=str(EXPOSURE),
        electric_gain=0,
        shots_per_receiver=shots,
        simulated_receiver_counts=counts,
        fifth_order_detector_probabilities_by_arm=[
            list(map(str, row)) for row in templates
        ],
        simultaneous_coverage=0.99,
        statistical_halfwidth=count_error,
        maximum_probability_truncation_error=max(map(max, errors)),
        inferred_weight_intervals=inferred,
        inferred_material_change=energy_interval,
        held_minus_receivers=checks,
        disclosed_weights=list(map(str, weights)),
        independent_work=str(
            sum(w * e for w, e in zip(weights, energies, strict=True)) - energies[0]
        ),
    )


def tidal_echo():
    # Centre radar radius r=(return-send)/2 and radar time t=(send+return)/2
    # in these charts, in units of the centre's own clock. Initially stationary
    # geodesic markers at +/-b obey r''=-(1-r'^2) Omega'/Omega.
    b, t = Q(1, 8), Q(1, 4)
    result = {}
    for a in (Q(-1, 16), Q(0), Q(1, 16)):
        # Before exit from [b/2,3b/2], |r''|<=K, so |r'|<=Kt and
        # |r-b|<=Kt^2/2; the latter proves the assumed interval by continuation.
        k = 2 * abs(a) * (3 * b / 2) / (1 - abs(a) * (3 * b / 2) ** 2)
        delta = k * t * t / 2
        assert delta < b / 2 and k * t < 1
        rlo, rhi = b - delta, b + delta
        low = 2 * abs(a) * rlo * (1 - (k * t) ** 2) / (1 + abs(a) * rhi**2)
        high = 2 * abs(a) * rhi / (1 - abs(a) * rhi**2)
        sign = 1 if a < 0 else -1 if a > 0 else 0
        # L=r_right+r_left; its fractional change equals (r(t)-b)/b by symmetry.
        interval = sorted([x * sign * t * t / (2 * b) for x in (low, high)])
        acc = -2 * a / (1 + a * b * b)
        assert 12 * acc / (2 + b * b * acc) == -12 * a
        result[str(a)] = dict(
            central_Guu=str(-12 * a),
            initial_fractional_acceleration=str(acc),
            fractional_gap_change_bounds=list(map(str, interval)),
            decimal_bounds=[float(z) for z in interval],
        )
    assert result["-1/16"]["decimal_bounds"][0] > 0.0038
    assert result["1/16"]["decimal_bounds"][1] < -0.0038
    return dict(
        initial_each_radar_range=str(b),
        evaluated_central_radar_time=str(t),
        by_conformal_parameter=result,
    )


def run():
    file = birth.ARCHIVE / birth.RELEASE / "observations" / birth.RUN / "manifest.json"
    assert sha256(file.read_bytes()).hexdigest() == birth.MANIFEST
    rows, graph = birth.stage.graph_for(birth.stage.CAMERAS, "face")
    variants = birth.prepare(rows, graph)
    reachable = set().union(*(set(w[0]) for w in variants.values()))
    for _ in range(5):
        assert all(all(u is not None for u in rows[v][4]) for v in reachable)
        reachable |= {u for v in reachable for u in graph[v]}
    acts = birth.generator(graph)
    four, templates, errors, energies = [], [], [], []
    for arm in ARMS:
        word = variants[arm]
        assert selections(word) == ()
        at = [fourth_orders(acts, word, g) for g in (-1, 0, 1)]
        four.append(at)
        load, exchange, electric, _ = acts(word)
        assert electric == Q(23, 18)
        energy = load + exchange
        energies.append(energy)
        p, err = finite_ports(acts, word, energy)
        templates.append(p)
        errors.append(err)
        acts.cache_clear()
    gain = sp.symbols("g")
    cols = []
    minus = []
    for coefficients in four:
        c = [
            base + gain * (hi - lo) / 2 + gain**2 * (hi + lo - 2 * base) / 2
            for lo, base, hi in zip(*coefficients, strict=True)
        ]
        minus.append(4 * (c[4] - c[5]))
        c[2] /= 2  # Two leading exits at the donor; put this gate on the same scale.
        cols.append(sp.Matrix([4 * (p - c[3]) for p in c[:3]]))
    response = sp.Matrix.hstack(*(column - cols[0] for column in cols[1:]))
    determinant = sp.factor(response.det())
    assert determinant.subs(gain, 0) != 0 and determinant.subs(gain, 1) != 0
    assert response[0, 0] == response[0, 2] == response[1, 1] == response[1, 2] == 0
    energy_per_contrast = sp.factor((energies[2] - energies[0]) / response[0, 1])
    minus_per_contrast = sp.factor((minus[2] - minus[0]) / response[0, 1])
    for j in range(3):
        assert (
            sp.simplify(
                energy_per_contrast * response[0, j] - (energies[j + 1] - energies[0])
            )
            == 0
        )
        assert (
            sp.simplify(minus_per_contrast * response[0, j] - (minus[j + 1] - minus[0]))
            == 0
        )
    return dict(
        release=birth.RELEASE,
        run=birth.RUN,
        manifest_sha256=birth.MANIFEST,
        camera_sha256=sha256(
            (birth.stage.CAMERAS / "face.json").read_bytes()
        ).hexdigest(),
        source_arms=ARMS,
        complete_material_energy=list(map(str, energies)),
        positive_charge_ports=POSITIVE,
        positive_absence_gate=DONOR,
        negative_charge_ports=NEGATIVE,
        fourth_order_positive_contrast_columns_by_arm=[
            list(map(str, response.col(j))) for j in range(3)
        ],
        contrast_determinant=str(determinant),
        energy_per_first_positive_contrast=str(energy_per_contrast),
        negative_contrast_per_first_positive_contrast=str(minus_per_contrast),
        held=held(templates, errors, energies),
        conformal_comparison=tidal_echo(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = json.dumps(run(), indent=2) + "\n"
    receipt = HERE / "readings.json"
    if args.verify:
        assert receipt.read_text() == out
    else:
        receipt.write_text(out)
    print(
        "Verified four-arm reconstruction, held charge forecasts and finite tidal echo controls."
    )
