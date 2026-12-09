"""Read a charged contact's scattered field at a separate observer on the tagged aperture."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from math import ceil, floor, log, sqrt
from pathlib import Path

import numpy as np
import sympy as sp
from mpmath.ctx_iv import MPIntervalContext

from .....electric import ElectricField, swap_term
from ....row_26.tagged_mass_response.remote_calorimeter import calorimeter as meter

HERE = Path(__file__).resolve().parent
CONTACT = (203, 200)
LAUNCH = (248, 251)
READ = (202, 249)  # flux entering 249 from 202
DWELLS = (120, 540)
SHOTS = 2**21
IV = MPIntervalContext()
IV.dps = 40


def interval(q):
    q = Q(q)
    return IV.mpf(q.numerator) / q.denominator


def prob(f, dwell):
    """Born probability for the weak/colour swap on 203--200 at incident flux f."""
    moved = swap_term(5, 1, f)
    assert moved.flux == f + 4 and (moved.left, moved.right) == (1, 5)
    bias = (moved.flux**2 - f**2) / 18
    gap2 = interval(1 + bias**2)
    return (1 - IV.cos(dwell * IV.sqrt(gap2))) / (2 * gap2)


def enclosure(x):
    return [floor(float(x.a) * 1e11) / 1e11, ceil(float(x.b) * 1e11) / 1e11]


def decode(pre, post, tag):
    # Subtract the separately known direct-tag contribution; both readings are at 249.
    return int(post - 3 * pre - tag * Q(314, 729) > Q(2, 9))


def compare(geometry, initial, launch_at, exchange):
    field = ElectricField(initial, initial, faces=geometry["faces"])
    if launch_at == 0:
        field.apply_term(*LAUNCH, swap_term(1, 4, field.read(*LAUNCH)))
    assert field.read(*READ) == 0
    field.step()
    front = field.read(*READ)
    if launch_at == 1:
        field.apply_term(*LAUNCH, swap_term(1, 4, field.read(*LAUNCH)))
    field.step()
    pre, incoming = field.read(*READ), field.read(*CONTACT)
    if exchange:
        field.apply_term(*CONTACT, swap_term(5, 1, incoming))
    field.step()
    post = field.read(*READ)
    # The opposite local tap uses the same one incident face at all three bookings.
    assert post == field.read(249, 251)
    return front, pre, incoming, post


def read_table(geometry, owners, edges, words):
    raw = {(a, b): f for a, b, f in geometry["electric"]}
    table, scores = [], [[], []]
    one_read = {(t, x): set() for t in (0, 1) for x in (0, 1)}
    assert [geometry["stocks"][str(i)] for i in (*LAUNCH, *CONTACT)] == [1, 4, 5, 1]
    for _, fields in words:
        initial = raw.copy()
        for (i, j), f in zip(edges, fields, strict=True):
            a, b = owners[i], owners[j]
            initial[min(a, b), max(a, b)] = f if a < b else -f
        records = {}
        for tag in (0, 1):
            for swap in (0, 1):
                front, pre, incoming, post = compare(
                    geometry, initial, 0 if tag else None, swap
                )
                assert decode(pre, post, tag) == swap
                records[tag, swap] = (front, pre, incoming, post)
                one_read[tag, swap].add(post)
                scores[swap].append(post - 3 * pre - tag * Q(314, 729))
            assert records[tag, 1][3] - records[tag, 0][3] == Q(4, 9)
        expected = (-Q(1, 9), -Q(7, 27), Q(7, 27), -Q(253, 729))
        for swap in (0, 1):
            assert (
                tuple(a - b for a, b in zip(records[1, swap], records[0, swap]))
                == expected
            )
        for swap in (0, 1):
            late = compare(geometry, initial, 1, swap)
            assert late[0] == records[0, swap][0]
            assert late[1] - records[0, swap][1] == -Q(1, 9)
            assert late[2] - records[0, swap][2] == Q(1, 9)
            records[2, swap] = late
        table.append(records)
    assert min(scores[1]) > max(scores[0])
    assert all(one_read[tag, 0] & one_read[tag, 1] for tag in (0, 1))
    return table, [[str(min(group)), str(max(group))] for group in scores]


def source_mixtures(h, selectors):
    doc = json.loads(
        (meter.HERE.parent / "released_source/central-variance.json").read_bytes()
    )
    diagonal, _, _ = meter.matched_rim.stationary_diagonals(h, selectors)
    arms, energies = [], []
    for spec in (doc, doc["independent_comparison"]):
        signed = sp.Matrix(
            [
                sp.Rational(spec["selector_weights"].get(str(i), "0"))
                for i in range(selectors.cols)
            ]
        )
        pair = [
            diagonal * signed.applyfunc(lambda x: max(sign * x, 0)) for sign in (1, -1)
        ]
        energy = (h.diagonal() * selectors * signed)[0]
        assert (h.diagonal() * (pair[0] - pair[1]))[0] == energy > 0
        arms.append(pair)
        energies.append(energy)
    held = [(arms[0][i] + 2 * arms[1][i]) / 3 for i in (0, 1)]
    e1, e2 = energies
    equal = [(e2 * arms[0][i] + e1 * arms[1][1 - i]) / (e1 + e2) for i in (0, 1)]
    assert (h.diagonal() * (equal[0] - equal[1]))[0] == 0
    return held, equal, (e1 + 2 * e2) / 3, arms, energies


def public_source(table, held, equal, energy):
    """Compact exact inputs for an independent optical audit at the contact."""
    bins = sorted({r[0, 0][2] for r in table})
    sources = {}
    for name, (high, low), expected in (
        ("held", held, energy),
        ("equal_energy", equal, 0),
    ):
        weights = [
            sum(
                w
                for record, w in zip(table, high - low, strict=True)
                if record[0, 0][2] == f
            )
            for f in bins
        ]
        denominator = sp.ilcm(*(w.q for w in weights))
        sources[name] = dict(
            energy_contrast=str(expected),
            denominator=str(denominator),
            signed_numerators=[str(w * denominator) for w in weights],
        )
    return dict(blank_flux_bins=list(map(str, bins)), contrasts=sources)


def response_identity(table, basis, energies):
    """Use the three attainable tag strengths and the exact two matched selector directions."""
    f = sp.Symbol("f")
    q0, q1, q2 = 0, sp.Rational(1, 9), sp.Rational(7, 27)

    def sixth(q):
        # (4/9) times the sixth contact-action derivative of the swap probability at zero.
        return sp.Rational(2, 9) * (1 + (4 * (f + q + 2) / 9) ** 2) ** 2

    divided = ((sixth(q2) - sixth(q1)) / (q2 - q1) - (sixth(q1) - sixth(q0)) / q1) / q2
    polynomial = sp.Poly(divided, f)
    assert polynomial.degree() == 2
    second, first, constant = polynomial.all_coeffs()
    incoming = sp.Matrix([[r[0, 0][2] for r in table]])
    squares = incoming.applyfunc(lambda x: x**2)
    coefficient = sp.Rational(7, 729) * second
    assert coefficient == sp.Rational(7168, 14348907)
    for (high, low), energy in zip(basis, energies, strict=True):
        contrast = high - low
        assert sum(contrast) == 0 and (incoming * contrast)[0] == 0
        assert (squares * contrast)[0] == sp.Rational(7, 729) * energy
        per_word = incoming.applyfunc(lambda x: polynomial.eval(x))
        assert (per_word * contrast)[0] == coefficient * energy
    return dict(
        tag_flux_increments=list(map(str, (q0, q1, q2))),
        far_sixth_divided_quadratic_coefficients=list(
            map(str, (second, first, constant))
        ),
        matched_flux_variance_per_energy="7/729",
        source_to_far_sixth_divided_per_energy=str(coefficient),
    )


def observed_law(table, weights, dwell, tag):
    # Group by the actual pair of readings. The stock outcome is private to 203.
    law = {}
    swapped = interval(0)
    for records, weight in zip(table, weights, strict=True):
        chance = prob(records[tag, 0][2], dwell)
        swapped += interval(weight) * chance
        for outcome, portion in enumerate((1 - chance, chance)):
            _, pre, _, post = records[tag, outcome]
            key = (pre, post)
            law[key] = law.get(key, interval(0)) + interval(weight) * portion
    return law, swapped


def score(table, arms, dwell, rng=None):
    delta = interval(0)
    result, observed = {}, 0
    for arm_name, weights, arm_sign in zip(
        ("higher", "reference"), arms, (1, -1), strict=True
    ):
        for tag in (0, 1):
            law, swap = observed_law(table, weights, dwell, tag)
            sign = arm_sign * (2 * tag - 1)
            delta += sign * swap
            if rng is not None:
                pairs = sorted(law)
                counts = rng.multinomial(SHOTS, [float(law[p].mid) for p in pairs])
                observed += sign * sum(
                    int(n) * decode(*p, tag) for n, p in zip(counts, pairs)
                )
                result[f"{arm_name}_{'tag' if tag else 'blank'}"] = counts.tolist()
                result[f"flux_pairs_{tag}"] = [
                    [str(pre), str(post)] for pre, post in pairs
                ]
    result["exchange_contrast"] = enclosure(delta)
    result["far_field_contrast"] = enclosure(delta * interval(Q(4, 9)))
    if rng is not None:
        # Four independent binary means per contrast. Simultaneous coverage for both dwells.
        # Each of four means changes by <= dwell error/2 plus source preparation TV.
        radius = sqrt(2 * log(400) / SHOTS) + 4 * (1e-6 / 2 + 1e-7)
        estimate = observed / SHOTS
        assert estimate - radius < float(delta.a) <= float(delta.b) < estimate + radius
        result["decoded_count_contrast"] = round(estimate, 10)
        result["field_from_counts_99"] = [
            floor((estimate - radius) * 4 / 9 * 1e8) / 1e8,
            ceil((estimate + radius) * 4 / 9 * 1e8) / 1e8,
        ]
    return result


def run(archive):
    if not __debug__:
        raise RuntimeError("This verifier requires assertions.")
    geometry, owners, edges, words, h, _, selectors = meter.chamber(archive)
    if archive:
        manifest = (
            archive
            / geometry["release"]
            / "observations"
            / geometry["run"]
            / "manifest.json"
        )
        assert (
            hashlib.sha256(manifest.read_bytes()).hexdigest()
            == geometry["manifest_sha256"]
        )
    table, bounds = read_table(geometry, owners, edges, words)
    held, equal, energy, basis, energies = source_mixtures(h, selectors)
    coefficient = response_identity(table, basis, energies)
    rng = np.random.default_rng(2492031209)
    runs = {str(t): score(table, held, t, rng) for t in DWELLS}
    controls = {str(t): score(table, equal, t) for t in DWELLS}
    for result in runs.values():
        low, high = result["field_from_counts_99"]
        assert low * high > 0
    for result in controls.values():
        low, high = result["far_field_contrast"]
        assert low * high > 0
    return dict(
        release=geometry["release"],
        run=geometry["run"],
        manifest_sha256=geometry["manifest_sha256"],
        sharp_words=len(table),
        roles={"launch": LAUNCH, "contact": CONTACT, "inward_read_at_249": READ},
        dwells=DWELLS,
        copies_per_bank=SHOTS,
        held_energy_contrast=float(energy),
        swap_decoder_ranges=bounds,
        first_local_tag_increment="-1/9",
        contact_to_next_far_gain="4/9",
        source_to_propagation=coefficient,
        exact_source_inputs=public_source(table, held, equal, energy),
        held=runs,
        equal_energy_controls=controls,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        if raw != (HERE / "result.json").read_text():
            raise ValueError("Remote scattering receipt differs")
        print(
            "Verified both source contrasts, raw far-receiver counts and forced-contact controls."
        )
    else:
        print(raw, end="")
