"""Weigh and release the original charge and neutral partner on the same registered contacts."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import permutations
import json
from math import factorial, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, swap_term
from ...row_02.energy_exchange import staged_echo as stage

HERE = Path(__file__).resolve().parent
DATA = HERE / "readings.json"
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r3000"
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
SHOTS = 2**22
TIMES = (Q(1, 4), Q(1, 2))
ROOT = stage.RECEIVER
BIRTH = stage.SOURCE
PARTNER = stage.PARTNER


def prepare(rows, graph):
    stocks = stage.form(0)[2]
    # Dress each step with its actual flux. The two signs on a settled seam agree.
    _, initial, _ = stage.form(0)
    flux = {
        (min(a, b), max(a, b)): (v if a < b else -v) for (a, b), v in initial.items()
    }
    edge = tuple(sorted((BIRTH, ROOT)))
    term = swap_term(stocks[BIRTH], stocks[ROOT], 0)
    flux[edge] = term.flux if BIRTH < ROOT else -term.flux
    stocks[BIRTH], stocks[ROOT] = term.left, term.right
    assert stocks[ROOT] == 5 and stocks[PARTNER] == 4
    assert rows[BIRTH][6][rows[BIRTH][4].index(PARTNER)] == 18
    # Each nonvacant label occurs exactly once in this dressed chamber.
    positions = tuple(
        next(u for u, v in stocks.items() if v == label) for label in range(1, 6)
    )
    assert sum(bool(v) for v in stocks.values()) == 5
    field = tuple(sorted((a, b, v) for (a, b), v in flux.items() if v))
    variants = {"park": (positions, field)}
    for v in sorted(graph[PARTNER]):
        assert v not in positions
        assert swap_term(4, 0).flux == 0
        places = list(positions)
        places[3] = v
        variants[str(v)] = (tuple(places), field)
    return variants


def generator(graph):
    @cache
    def acts(word):
        positions, packed = word
        occupied = {u: i + 1 for i, u in enumerate(positions)}
        field = {(a, b): v for a, b, v in packed}
        bonds = {tuple(sorted((u, v))) for u in positions for v in graph[u]}
        unequal_load = unequal_stock = 0
        swapped = []
        for a, b in sorted(bonds):
            x, y = occupied.get(a, 0), occupied.get(b, 0)
            if x == y:
                continue
            unequal_load += bool(x) != bool(y)
            unequal_stock += 1
            f = field.get((a, b), 0)
            action = swap_term(x, y, f)
            assert action.amplitude == 1
            places = list(positions)
            if x:
                places[x - 1] = b
            if y:
                places[y - 1] = a
            changed = field.copy()
            if action.flux:
                changed[a, b] = action.flux
            else:
                changed.pop((a, b), None)
            swapped.append(
                (
                    tuple(places),
                    tuple(sorted((s, t, v) for (s, t), v in changed.items())),
                )
            )
        assert len(set(swapped)) == unequal_stock
        return (
            8 * unequal_load,
            Q(unequal_stock, 2),
            Q(sum(v * v for v in field.values()), 18),
            swapped,
        )

    return acts


def propagate(acts, current, electric_gain):
    nxt = defaultdict(Q)
    for word, weight in current.items():
        load, exchange, electric, steps = acts(word)
        nxt[word] += weight * (load + exchange + electric_gain * electric)
        for step in steps:
            nxt[step] -= weight / 2
    return dict(nxt)


def full_coefficients(acts, word, targets, gain):
    one = propagate(acts, {word: Q(1)}, gain)
    two = propagate(acts, one, gain)
    three = propagate(acts, two, gain)
    report = {}
    for receiver in targets:
        c2 = sum(v * v for (sites, _), v in one.items() if sites[4] == receiver)
        c4 = sum(v * v for (sites, _), v in two.items() if sites[4] == receiver) / 4
        c4 -= (
            sum(v * three.get(w, 0) for w, v in one.items() if w[0][4] == receiver) / 3
        )
        assert c2 == Q(1, 4)
        report[receiver] = c4
    full_variance = sum(v * v for w, v in one.items() if w != word)
    load, exchange, _, _ = acts(word)
    assert 2 * full_variance == exchange
    return report


def finite_probs(acts, word, targets, t, energy):
    """Independent full release. Each Taylor power acts on dressed native words."""
    vectors = [{word: Q(1)}]
    for _ in range(5):
        prior = vectors[-1]
        next_raw = propagate(acts, prior, 0)
        next_vec = {
            w: z - energy * prior.get(w, 0)
            for w, z in next_raw.items()
            if z != energy * prior.get(w, 0)
        }
        vectors.append(next_vec)
    upper_norm = max(energy, 135 - energy)
    amp_norm = sqrt(float(sum(x * x for x in vectors[5].values())))
    err_re = float(t**6 * upper_norm / factorial(6)) * amp_norm
    err_im = float(t**7 * upper_norm**2 / factorial(7)) * amp_norm
    amplitude = defaultdict(complex)
    for k, vec in enumerate(vectors):
        factor = (-1j * float(t)) ** k / factorial(k)
        for key, x in vec.items():
            amplitude[key] += factor * float(x)
    out = []
    for owner in targets:
        here = [v for key, v in amplitude.items() if key[0][4] == owner]
        re2 = sum(v.real**2 for v in here)
        im2 = sum(v.imag**2 for v in here)
        p = re2 + im2
        # Odd and even powers are in quadrature. Only the much smaller real
        # projection multiplies the sixth-order amplitude error at first order.
        bound = (
            err_re * (2 * sqrt(re2) + err_re)
            + err_im * (2 * sqrt(im2) + err_im)
            + 3e-15
        )
        out.append((p, bound))
    return out


def port_ratio(p1, p2):
    return (p1 - p2) / (p1 + p2) ** 2


def ratio_box(reads):
    (a, ae), (b, be) = reads
    assert 0 < a - ae and 0 < b - be and a + ae < 3 * (b - be) and b + be < 3 * (a - ae)
    return [port_ratio(a - ae, b + be), port_ratio(a + ae, b - be)]


def held_weighing(acts, sources, targets, data):
    """Blind port inversion for a mixture whose complete energy is withheld."""
    # The signal needs no calibrated clock for its limiting value. Fix the same
    # short action here to bound the difference from that limit.
    t = Q(1, 128)
    shots = 2**56
    rng = np.random.default_rng(2026120902)
    panels = {}
    asympt = {}
    for label, key in sources.items():
        source = data[label]
        panels[label] = finite_probs(
            acts, key, targets, t, Q(source["complete_material_energy"])
        )
        a, b = (Q(source["full_release_fourth_order"][str(u)][0]) for u in targets)
        asympt[label] = float(4 * (a - b))
    # Unknown weights over the four tested source preparations. Bound the deviation
    # of every mixture's finite ratio from its limiting ratio. Both numerator
    # and the denominator sum before squaring are affine in the preparation.
    lead = float(t * t / 2)
    sums = [a + b for (a, _), (b, _) in panels.values()]
    normalization = max(abs(lead**2 / u**2 - 1) for u in [min(sums), max(sums)])
    numerator = max(
        abs((r[0][0] - r[1][0]) / lead**2 - asympt[k]) for k, r in panels.items()
    )
    finite_bias = (
        numerator + (max(map(abs, asympt.values())) + numerator) * normalization
    )
    # Sampling uses the fifth-order propagated probabilities. Certify the
    # departure of the exact native probabilities before treating counts as reads.
    systematic = max(e for p in panels.values() for _, e in p)
    assert max(p for rows in panels.values() for p, _ in rows) + systematic < 3e-5
    x = log(2 * 4 / 0.01)
    statistical = sqrt(2 * 3e-5 * x / shots) + 2 * x / (3 * shots)
    # Each mixture contribution must come from an independent copy, including
    # the control that has identical complete energy but a different port response.
    alternatives = sorted(k for k in sources if k not in ("park", str(BIRTH)))
    weights = {
        "park": Q(1, 8),
        str(BIRTH): Q(3, 8),
        alternatives[0]: Q(1, 4),
        alternatives[1]: Q(1, 4),
    }
    mixtures = {"reference": {"park": Q(1)}, "held": weights}
    results = {}
    for name, cohort in mixtures.items():
        probs = [
            sum(float(w) * panels[k][i][0] for k, w in cohort.items()) for i in range(2)
        ]
        counts = rng.multinomial(shots, probs + [1 - sum(probs)])[:2]
        cb = ratio_box([(n / shots, statistical + systematic) for n in counts])
        results[name] = dict(counts=counts.tolist(), finite_ratio_interval=cb)
    ref, test = [results[n]["finite_ratio_interval"] for n in mixtures]
    contrast = [test[0] - ref[1] - 2 * finite_bias, test[1] - ref[0] + 2 * finite_bias]
    # Truncation errors have already been included for the counted panels.
    # The ratio-to-limit bias was computed on approximate panel means, so also
    # allow its interval diameter under the same pointwise comparison.
    bound = max(
        max(abs(x - port_ratio(r[0][0], r[1][0])) for x in ratio_box(r))
        for r in panels.values()
    )
    # Monotonicity gives a uniform Lipschitz bound for all mixtures as well.
    pmin = min(p for r in panels.values() for p, _ in r) - systematic
    pmax = max(p for r in panels.values() for p, _ in r) + systematic
    slope = 4 * pmax / (2 * pmin) ** 3
    exact_bias = 2 * systematic * slope
    assert bound <= exact_bias
    contrast = [contrast[0] - 2 * exact_bias, contrast[1] + 2 * exact_bias]
    energy = [-24 / 17 * x for x in reversed(contrast)]
    actual = (
        sum(w * Q(data[k]["complete_material_energy"]) for k, w in weights.items()) - 86
    )
    assert energy[0] <= float(actual) <= energy[1] < 0
    return dict(
        native_exposure=str(t),
        field_energy_gain_during_acquisition=0,
        shots_per_cohort=shots,
        complete_work_withheld=str(actual),
        source_weights={k: str(v) for k, v in weights.items()},
        port_prob_error_bound=systematic,
        simultaneous_99_count_halfwidth=statistical,
        ratio_finite_duration_bias=finite_bias + exact_bias,
        receiver_banks=results,
        inferred_work_interval=energy,
        predicted_negative_fraction_interval=[-z / 33 for z in reversed(energy)],
    )


def booked_chamber(graph, positions, aperture, rng):
    """Independent finite-exposure acquisition. Only native bonds within the seven homes are booked."""
    tags = list(permutations(aperture, 2))  # Ordered lower and upper tag
    bonds = sorted(
        {tuple(sorted((u, v))) for u in aperture for v in graph[u] if v in aperture}
    )
    assert len(bonds) == 6 and len(tags) == 42
    H = np.zeros((42, 42))
    for j, pair in enumerate(tags):
        for a, b in bonds:
            labels = {pair[0]: 5, pair[1]: 4}
            x, y = labels.get(a, 0), labels.get(b, 0)
            H[j, j] += 8 * int(bool(x) != bool(y))
            if x == y:
                continue
            term = swap_term(x, y)
            assert term.flux == CHARGE_THIRDS[y] - CHARGE_THIRDS[x]
            exchanged = tuple(b if u == a else a if u == b else u for u in pair)
            H[tags.index(exchanged), j] -= 0.5
            H[j, j] += 0.5
    assert np.array_equal(H, H.T)
    vals, vecs = np.linalg.eigh(H)
    initial = tags.index((positions[4], positions[3]))
    results = []
    for interval in TIMES:
        reference = expm(-1j * float(interval) * H)[:, initial]
        # Acquire independently from the port-count probabilities by spectral evolution.
        arrived = vecs @ (np.exp(-1j * float(interval) * vals) * vecs[initial, :])
        assert np.max(abs(arrived - reference)) < 1e-12
        p = [
            sum(abs(arrived[i]) ** 2 for i, z in enumerate(tags) if z[0] == u)
            for u in aperture
        ]
        observed = rng.multinomial(SHOTS, p)
        truth = [
            sum(abs(reference[i]) ** 2 for i, z in enumerate(tags) if z[0] == u)
            for u in aperture
        ]
        results.append(
            dict(
                exposure=str(interval),
                forecast=[round(v, 12) for v in truth],
                endpoint_counts=observed.tolist(),
            )
        )
    return dict(active_contact_mean=float(H[initial, initial]), measurements=results)


def run():
    manifest = ARCHIVE / RELEASE / "observations" / RUN / "manifest.json"
    assert sha256(manifest.read_bytes()).hexdigest() == MANIFEST
    rows, graph = stage.graph_for(stage.CAMERAS, "face")
    variants = prepare(rows, graph)
    targets = [BIRTH] + sorted(set(graph[ROOT]) - {BIRTH})
    aperture = [ROOT, *targets, PARTNER, *sorted(set(graph[PARTNER]) - {BIRTH})]
    # Verify complete enrollment for every possible nonvacant site in all three generator applications.
    touched = set().union(*(set(word[0]) for word in variants.values()))
    for _ in range(5):
        assert all(all(u is not None for u in rows[v][4]) for v in touched)
        touched |= {u for v in touched for u in graph[v]}
    acts = generator(graph)
    rng = np.random.default_rng(2026120901)
    outcome = {}
    eps = sqrt(log(2 * len(variants) * len(TIMES) * len(aperture) / 0.01) / (2 * SHOTS))
    for label, word in variants.items():
        load, exchange, electric, _ = acts(word)
        coefficients = [full_coefficients(acts, word, targets, g) for g in (-1, 0, 1)]
        # c4 depends at most quadratically on the electric weight since the first arrival needs a swap.
        polynomials = {}
        for u in targets:
            lo, base, hi = [c[u] for c in coefficients]
            polynomials[str(u)] = list(
                map(str, (base, (hi - lo) / 2, (hi + lo) / 2 - base))
            )
        chamber = booked_chamber(graph, word[0], aperture, rng)
        for panel in chamber["measurements"]:
            assert (
                max(
                    abs(n / SHOTS - p)
                    for n, p in zip(
                        panel["endpoint_counts"], panel["forecast"], strict=True
                    )
                )
                < eps
            )
        outcome[label] = dict(
            complete_material_energy=str(load + exchange),
            load=str(load),
            exchange=str(exchange),
            electric_energy=str(electric),
            return_probability_quadratic_loss=str(exchange / 2),
            full_release_fourth_order=polynomials,
            chamber=chamber,
        )
    assert (
        outcome["park"]["complete_material_energy"] == "86"
        and outcome[str(BIRTH)]["complete_material_energy"] == "53"
    )
    assert all(
        outcome[str(v)]["complete_material_energy"] == "86" for v in aperture[-2:]
    )
    for k, row in outcome.items():
        left, right = (row["full_release_fourth_order"][str(u)] for u in targets[1:])
        diff = [4 * (Q(x) - Q(y)) for x, y in zip(left, right, strict=True)]
        ref = [
            4 * (Q(x) - Q(y))
            for x, y in zip(
                *(
                    outcome["park"]["full_release_fourth_order"][str(u)]
                    for u in targets[1:]
                ),
                strict=True,
            )
        ]
        change = [x - y for x, y in zip(diff, ref, strict=True)]
        assert (
            change[1:] == [0, 0]
            and -Q(24, 17) * change[0] == Q(row["complete_material_energy"]) - 86
        )
        row["normalized_two_port_contrast_vs_park"] = str(change[0])
    held = held_weighing(acts, variants, targets[1:], outcome)
    return dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=MANIFEST,
        held_relative_weighing=held,
        camera_sha256=sha256((stage.CAMERAS / "face.json").read_bytes()).hexdigest(),
        cast=dict(
            charged_owner=ROOT, natal_pair=[BIRTH, PARTNER], receiver_order=targets
        ),
        aperture_endpoint_order=aperture,
        registered_bonds=sorted(
            [u, v] for u in aperture for v in graph[u] if v in aperture and v > u
        ),
        complete_cutoff_checked=len(touched),
        shots_per_panel=SHOTS,
        simultaneous_99_halfwidth=round(eps, 10),
        target_probability_quadratic="1/4",
        variants=outcome,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    receipt = json.dumps(run(), indent=2) + "\n"
    if options.verify:
        assert receipt == DATA.read_text()
    else:
        DATA.write_text(receipt)
    print(
        "Verified full local release coefficients, complete energy and finite-duration charge arrivals."
    )
