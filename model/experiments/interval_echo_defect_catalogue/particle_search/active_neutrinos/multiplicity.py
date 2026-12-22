"""Compare one, three and five prepared excitations on the 45-dimer receiver."""

from math import pi, sqrt
from types import SimpleNamespace

import numpy as np

from model.candidate_laws.interval_echo.openwave.row_09_neutral.critical_emission import (
    mode_reader,
)
from model.candidate_laws.interval_echo.openwave.submission_preparation.row_09.confirmation import instrument


def matched_sources(guide, clocks, flights):
    # Each clock is linear in the 2n real Majorana coordinates. Its real
    # and imaginary rows, and the addressed local coordinates, suffice.
    # Local parity-even observables of the four end dimers have no string
    # outside them. Odd local moments vanish for all three parity eigenstates.
    local = np.eye(2 * guide.n)[[0, 1, *range(2 * guide.n - 8, 2 * guide.n)]]
    rows = np.vstack(
        [local, *[part for v, _, _ in clocks for part in (v.real, v.imag)]]
    )
    constraints = np.vstack(
        [rows @ flight @ guide.modes for flight in flights]
        + [np.eye(guide.n, dtype=complex)[1]]
    )
    # Normalize rows to test even the faint side lobes on their own scale.
    constraints /= np.linalg.norm(constraints, axis=1)[:, None]
    _, _, right = np.linalg.svd(constraints, full_matrices=True)
    minimum_dark = guide.n - len(constraints)
    assert minimum_dark >= 4
    spectator = right[-4:].conj().T
    np.testing.assert_allclose(constraints @ spectator, 0, atol=3e-13, rtol=0)
    np.testing.assert_allclose(
        spectator.conj().T @ spectator, np.eye(4), atol=3e-13, rtol=0
    )
    v = guide.modes[:, 1]
    one = guide.c + 2 * np.imag(np.outer(v, v.conj()))
    hidden = guide.modes @ spectator
    sources = [one]
    for pair in (hidden[:, :2], hidden[:, 2:]):
        sources.append(sources[-1] + 2 * np.imag(pair @ pair.conj().T))
    # The inverse of the same adjacent-pulse compiler prepares each comparison
    # from a sharp exchange word in a frame whose first five columns we select.
    chosen = np.column_stack((np.eye(guide.n)[:, 1], spectator))
    _, _, complement = np.linalg.svd(chosen.conj().T, full_matrices=True)
    basis = np.column_stack((chosen, complement[5:].conj().T))
    control = SimpleNamespace(
        n=guide.n, r=guide.r, c=guide.c, modes=guide.modes @ basis
    )
    reader, blank, holds = mode_reader.analyzer(control)
    assert len(holds) <= guide.n * (2 * guide.n - 1)
    for multiplicity, cov in zip((1, 3, 5), sources, strict=True):
        expected = blank.copy()
        expected[:multiplicity] *= -1
        local = reader @ cov @ reader.T
        np.testing.assert_allclose(
            local[::2, 1::2], np.diag(expected), atol=4e-12, rtol=0
        )
        np.testing.assert_allclose(cov @ cov, -np.eye(2 * guide.n), atol=3e-12, rtol=0)
        relative = np.eye(2 * guide.n) + cov @ guide.c
        np.testing.assert_allclose(
            np.trace(relative) / 4, multiplicity, atol=4e-12, rtol=0
        )
        assert instrument.parity.orientation_parity(cov) == -1
    return sources, minimum_dark


def outcome(cov, parent_sign, width, transfer, clocks):
    weight, parent = instrument.far.read_exchange(cov, 0, parent_sign)
    balanced, neutral = instrument.neutral_after(parent, width, sqrt(1 - transfer))
    neutral_weight = weight * balanced
    read = neutral_weight * np.array(
        [
            instrument.emitter.three_exits(neutral, operator, False)
            for operator in clocks
        ]
    )
    vacuum = read[:, 0]
    inclusive = read[:, :2].sum(axis=1)
    outside = neutral_weight - inclusive.sum()
    assert outside >= 0
    # These two subnormalized terminal density matrices specify every charged
    # clock and complement on the opened aperture, including its other rails.
    charged = [
        weight * transfer * instrument.release.tail_stock(parent, width, sign)
        for sign in (-1, 1)
    ]
    charged_weights = [float(np.trace(r).real) for r in charged]
    np.testing.assert_allclose(
        neutral_weight + sum(charged_weights), weight, atol=6e-13, rtol=0
    )
    return weight, np.append(inclusive, outside), vacuum, charged


def compare_multiplicities(tape):
    n = 45
    guide = instrument.apparatus.Guide(n, "native", 1)
    labels = tape["full_positive_diagonal_bins"]
    clocks = [
        instrument.emitter.absorber(guide, 2 * pi * j / (2048 * guide.period))
        for j in labels
    ]
    holds = sorted(int(t) for t in tape["apertures"]["2"]["holds"])
    flights = [np.linalg.matrix_power(guide.r, h * n) for h in holds]
    sources, dimension = matched_sources(guide, clocks, flights)
    cases = []
    tol = 3e-11
    for hold, flight in zip(holds, flights, strict=True):
        arrived = [flight @ cov @ flight.T for cov in sources]
        for width, mount in tape["apertures"].items():
            transfer = mount["native_aperture"]["physical_transfer"]
            for sign in (1, -1, None):
                comparisons = [
                    outcome(c, sign, int(width), transfer, clocks) for c in arrived
                ]
                p, inclusive, vacuum, charged = comparisons[0]
                for (
                    other_p,
                    other_inclusive,
                    other_vacuum,
                    other_charged,
                ) in comparisons[1:]:
                    np.testing.assert_allclose(other_p, p, atol=tol, rtol=0)
                    np.testing.assert_allclose(
                        other_inclusive, inclusive, atol=tol, rtol=0
                    )
                    np.testing.assert_allclose(other_vacuum, 0, atol=tol, rtol=0)
                    for r, other_r in zip(charged, other_charged, strict=True):
                        assert np.linalg.norm(r - other_r, ord="nuc") < tol
                assert sum(vacuum) > 1e-5
                cases.append(
                    {
                        "periods_per_dimer": hold,
                        "mouth_dimers": int(width),
                        "parent_exchange": sign,
                        "parent_weight": p,
                        "balanced_clock_inclusive_then_outside": inclusive.tolist(),
                        "charged_exit_weights": [
                            float(np.trace(r).real) for r in charged
                        ],
                        "one_excitation_four_vacuum_probabilities": vacuum.tolist(),
                    }
                )
    return {
        "guide_dimers": n,
        "source_excitation_numbers": [1, 3, 5],
        "base_occupied_mode_number": 2,
        "common_spectator_subspace_dimension_at_least": dimension,
        "computed_inclusive_probability_and_charged_trace_norm_check_tolerance": tol,
        "ideal_vacuum_probabilities_for_three_and_five": [0] * len(labels),
        "calibration_cases": cases,
    }
