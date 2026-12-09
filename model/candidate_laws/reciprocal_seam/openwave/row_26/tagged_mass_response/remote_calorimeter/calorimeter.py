"""Recover stationary five-contact energy from a receiver's one-mark histogram."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor, log, sqrt
from pathlib import Path

import sympy as sp

from ..released_source import matched_rim
from ....row_27.tagged_clock_survey import measure as survey
from .....electric import ElectricField

HERE = Path(__file__).resolve().parent


def chamber(archive):
    geometry = json.loads((survey.HERE / "source.json").read_bytes())
    if archive is not None:
        assert geometry == survey.archive_fixture(archive)
    run = (
        None
        if archive is None
        else archive / geometry["release"] / "observations" / geometry["run"]
    )
    owners, edges, _ = matched_rim.release.archive(run)
    words, terms, swaps, _ = matched_rim.release.chamber(edges)
    groups = {}
    for i, (stock, _) in enumerate(words):
        key = stock[:2], tuple(sorted(stock[2:4])), tuple(sorted(stock[4:]))
        groups.setdefault(key, []).append(i)
    orbits = list(groups.values())
    selectors = sp.Matrix(
        len(words),
        len(orbits),
        lambda i, j: sp.Rational(int(i in orbits[j]), len(orbits[j])),
    )
    assert geometry["manifest_sha256"] == matched_rim.EXPECTED_SOURCE
    return (
        geometry,
        owners,
        edges,
        words,
        sum(terms, sp.zeros(len(words))),
        swaps,
        selectors,
    )


def flux_marks(geometry, owners, edges, words):
    """Only the receiver's seam and its own four previously calibrated marks are read."""
    flux = {(a, b): v for a, b, v in geometry["electric"]}
    fibers = []
    for _, fields in words:
        initial = flux.copy()
        for (i, j), value in zip(edges, fields, strict=True):
            a, b = owners[i], owners[j]
            initial[min(a, b), max(a, b)] = value if a < b else -value
        field = ElectricField(initial, initial, faces=geometry["faces"])
        readings = []
        for step in range(4):
            readings.append(field.read(203, 200))
            if step < 3:
                field.step()
        fibers.append(readings)
    return list(zip(*fibers))


def group_rows(values):
    bins = sorted(set(values))
    return bins, sp.Matrix([[int(x == b) for x in values] for b in bins])


def outside_control(h, swap, probabilities, response, selector_energy, gather):
    """Match the full dephased sharp-word distributions of accessible parity/selector mixtures."""
    n = h.rows
    m = 18 * h
    first = 0
    (other,) = [i for i in range(n) if swap[i, first]]
    power = sp.eye(n)
    traces, diagonals, off_diagonals = [], [], []
    for k in range(2 * n - 1):
        traces.append(power.trace())
        if k < n:
            diagonals.append(power.diagonal())
            off_diagonals.append(2 * power[first, other])
        if k < 2 * n - 2:
            power = power * m
    # Dephasing is the trace-orthogonal projection onto polynomials in the
    # simple-spectrum generator. The input here is |+><+| - |-><-|.
    gram = sp.Matrix(n, n, lambda i, j: traces[i + j])
    parity = (
        sp.Matrix.vstack(*diagonals).T
        * gram.inv(method="DM")
        * sp.Matrix(off_diagonals)
    )
    correction = response.inv(method="DM") * gather * parity
    assert sum(correction) == 0 and probabilities * correction == parity
    positive = correction.applyfunc(lambda x: max(0, x))
    negative = correction.applyfunc(lambda x: max(0, -x))
    norm = 1 + sum(positive)
    assert norm == 1 + sum(negative)
    # Arm A uses even parity plus negative selectors, B odd plus positives.
    difference = (2 * h[first, other] - (selector_energy * correction)[0]) / norm
    assert abs(difference) > sp.Rational(8, 100)
    return dict(
        even_and_odd_pair_word_indices=[first, other],
        parity_probability_per_arm=str(1 / norm),
        signed_selector_correction=[str(x / norm) for x in correction],
        all_30_sharp_probabilities_identical=True,
        energy_even_minus_odd_contact_units=float(difference),
    )


def run(archive=None):
    geometry, owners, edges, words, h, swaps, selectors = chamber(archive)
    word_prob, _, _ = matched_rim.stationary_diagonals(h, selectors)
    energies = h.diagonal() * selectors
    histories = flux_marks(geometry, owners, edges, words)
    assert [len(set(row)) for row in histories] == [1, 1, 14, 30]
    bins, gather = group_rows(histories[2])
    assert bins == [Fraction(i, 81) for i in range(-8, 6)]
    response = gather * word_prob
    weights = energies * response.inv(method="DM")
    assert weights * response == energies
    # The selector energy is conserved during dephasing.
    single = json.loads((survey.HERE / "matched-pilot.json").read_bytes())
    raised = json.loads((matched_rim.HERE / "matched-rim.json").read_bytes())
    span = float(max(weights) - min(weights))
    tests = {}
    for key, arms in single["protocols"].items():
        banks = arms["first_differential_mark_bank"]
        assert bins == list(map(Fraction, banks["outcomes"]))
        counts_a, counts_b = map(sp.Matrix, banks["counts"])
        n = banks["copies_per_arm"]
        assert sum(counts_a) == sum(counts_b) == n
        empirical = (weights * (counts_a - counts_b))[0] / n
        mix = raised["protocols"][key]["arm_selectors"]
        signed = sp.Matrix(
            [sp.Rational(mix.get(str(i), "0")) for i in range(selectors.cols)]
        )
        target = (energies * signed)[0]
        assert (weights * response * signed)[0] == target
        # Two bank differences; allocate 0.005 per comparison. With both
        # arms include the deposited dephasing and finite-selector allowances.
        half = span * (sqrt(log(400) / n) + 2 * sqrt(30) * 1e-8 + 8 / (2**32))
        lo = floor((float(empirical) - half) * 10**6) / 10**6
        hi = ceil((float(empirical) + half) * 10**6) / 10**6
        assert 0 < lo <= float(target) <= hi
        tests[key] = dict(
            exact_pre_read_contrast=float(target),
            receiver_estimate=float(empirical),
            simultaneous_99_interval=[lo, hi],
        )
    return dict(
        run=geometry["run"],
        manifest_sha256=geometry["manifest_sha256"],
        receiver=203,
        input_files={
            str(p.relative_to(HERE.parents[2])): sha256(p.read_bytes()).hexdigest()
            for p in (
                matched_rim.HERE / "source.json",
                matched_rim.HERE / "matched-rim.json",
                survey.HERE / "source.json",
                survey.HERE / "matched-pilot.json",
            )
        },
        mark_outcome_counts={
            str(i + 3): len(set(row)) for i, row in enumerate(histories)
        },
        mark_5_bins=[str(b) for b in bins],
        energy_weights=list(map(str, weights)),
        exact_selector_rank=14,
        existing_count_banks=tests,
        unrestricted_stationary_control=outside_control(
            h, swaps[0], word_prob, response, energies, gather
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Verification requires assertions.")
    result = run(options.archive)
    if options.verify:
        assert result == json.loads((HERE / "result.json").read_bytes())
        print(
            "Verified the mark-5 energy readout, both count banks and the indistinguishable stationary control."
        )
    else:
        print(json.dumps(result, indent=2))
