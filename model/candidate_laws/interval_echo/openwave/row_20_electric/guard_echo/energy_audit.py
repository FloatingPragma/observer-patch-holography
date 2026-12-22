"""Compare ordinary active-contact energies on the native echoed calendar."""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur

from ...row_09_neutral.critical_emission import apparatus
from ...row_09_neutral.critical_emission.cycle_energy import measure as short_cycle
from .. import experiment, schedule
from . import verify
from .recurrence import X, Z


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
LIGHT_FRACTION = 0.1
SHORT_CALENDAR_CUTOFF = 0.097
TOLERANCE = 3e-11


def calendar(duty):
    j, h = experiment.couplings(verify.CONTRAST)
    intra = schedule.DELTA
    inter = duty * intra * h / j
    wait, g = verify.link_phases(inter / 2)
    return intra, inter, wait, g


def mode_energy(degrees, duty):
    """Reduce the energy difference to contact comparisons before each pulse."""
    n = len(degrees) // 2
    j, h = experiment.couplings(verify.CONTRAST)
    intra, inter, wait, g = calendar(duty)
    elapsed = intra + inter + 4 * wait + 2 * pi
    mode = "native" if duty == 1 else "half"
    guide = apparatus.Guide(n, mode, 1)
    a, b, ga, gb = short_cycle.layers(n, inter / intra, 1)
    left = np.arange(0, 2 * n, 2)
    cross = left[1:] - 1
    vector = guide.modes[:, 0]
    change = 2 * np.imag(np.outer(vector, vector.conj()))
    after_a = a @ change @ a.T
    half_b = np.eye(2 * n)
    schedule.rotate_pairs(half_b, cross, j * inter)
    before_swap = half_b @ after_a @ half_b.T
    exchange_differences = before_swap[left, left + 1].copy()
    # Only the two endpoint phase factors of the first half-piece survive.
    # The unrotated Y expectations vanish in both fixed-parity references.
    exchange_differences[[0, -1]] *= g.real
    initial_exchange = -h * float(np.sum(change[left, left + 1]))
    after_short_ordering = j * float(np.sum(after_a[cross, cross + 1]))
    before_first_swap = -h * float(np.sum(exchange_differences))
    short_integral = intra * initial_exchange + inter * after_short_ordering
    short_value = short_integral / (intra + inter)
    short_check, _ = short_cycle.slope_and_error(guide, a, b, ga, gb)
    np.testing.assert_allclose(short_value, short_check, atol=TOLERANCE, rtol=0)
    swap_integral = pi * (before_first_swap + initial_exchange)
    ordinary = (short_integral + swap_integral) / elapsed
    isolated = isolated_parent_energy(degrees[:2], elapsed, intra)
    return {
        "dimers": n,
        "relative_link_duty": duty,
        "physical_period_exchange_units": elapsed,
        "phase_gap_per_physical_period": float(guide.phi[0] / elapsed),
        "contact_energy_differences": {
            "intradimer_before_short_pulse": initial_exchange,
            "interdimer_ordering_after_short_pulse": after_short_ordering,
            "intradimer_before_first_full_swap": before_first_swap,
            "intradimer_before_second_full_swap": initial_exchange,
        },
        "short_calendar_ordinary_difference": short_value,
        "elapsed_integral_short_and_echoed_ordering": short_integral,
        "elapsed_integral_two_full_swaps": swap_integral,
        "ordinary_energy_difference": ordinary,
        "isolated_parent_ordinary_energy_difference": isolated,
        "light_cutoff_from_isolated_parent": LIGHT_FRACTION * isolated,
        "ordinary_daughter_to_parent_ratio": ordinary / isolated,
    }


def isolated_parent_energy(degrees, elapsed, intra):
    """The two isolated orientation lines differ only during the three exchanges."""
    assert degrees[0] == degrees[1]
    h = verify.blank(degrees)[1:3, 1:3]
    symmetric = np.array([1.0, 1.0]) / sqrt(2)
    antisymmetric = np.array([1.0, -1.0]) / sqrt(2)
    gap = antisymmetric @ h @ antisymmetric - symmetric @ h @ symmetric
    np.testing.assert_allclose(gap, 1, atol=TOLERANCE, rtol=0)
    return float(gap * (intra + 2 * pi) / elapsed)


def physical_layer(degrees, parity, duration):
    """Full uncoded binary ports with the physical Hamiltonian in each matching."""
    blocks = []
    if parity is None:
        blocks.extend(np.diag([0, verify.private(d, 2)]) for d in degrees)
    else:
        if parity:
            blocks.append(np.diag([0, verify.private(degrees[0], 2)]))
        blocks.extend(
            verify.blank(degrees[i : i + 2]) for i in range(parity, len(degrees) - 1, 2)
        )
        if parity:
            blocks.append(np.diag([0, verify.private(degrees[-1], 2)]))
    value = np.array([[1.0 + 0j]])
    tangent = np.array([[0.0 + 0j]])
    for h in blocks:
        generator = -1j * duration * h
        rotation = expm(generator)
        tangent = np.kron(tangent, rotation) + np.kron(value, generator @ rotation)
        value = np.kron(value, rotation)
    return value, tangent


def physical_period(degrees, duty):
    intra, inter, wait, _ = calendar(duty)
    short = physical_layer(degrees, 0, intra)
    link = physical_layer(degrees, 1, inter / 4)
    phase = physical_layer(degrees, None, wait)
    swap = physical_layer(degrees, 0, pi)
    piece = (link, phase, link, phase, swap)
    value, tangent = short
    for step, step_tangent in (*piece, *piece):
        tangent = step_tangent @ value + step @ tangent
        value = step @ value
    integrated_energy = 1j * value.conj().T @ tangent
    np.testing.assert_allclose(integrated_energy, integrated_energy.conj().T, atol=TOLERANCE, rtol=0)
    return value, integrated_energy


def direct_check(degrees, duty):
    """Check phase derivatives using all physical binary port words on short guides."""
    n = len(degrees) // 2
    j, h = experiment.couplings(verify.CONTRAST)
    intra, inter, _, _ = calendar(duty)
    value, integrated_energy = physical_period(degrees, duty)
    kept, _ = verify.inventory(degrees)
    x_sum = sum(
        np.kron(np.kron(np.eye(2**i), X), np.eye(2 ** (n - 1 - i))) for i in range(n)
    )
    ordering = np.array(
        [sum(a * b for a, b in zip(spins[:-1], spins[1:], strict=True))
         for spins in product(np.diag(Z).real, repeat=n)]
    )
    framed = np.exp(-1j * j * inter * ordering)[:, None] * expm(1j * intra * h * x_sum)
    tri, basis = schur(framed, output="complex")
    np.testing.assert_allclose(tri, np.diag(tri.diagonal()), atol=TOLERANCE, rtol=0)
    index = np.argsort(-np.angle(tri.diagonal()))
    reduced = value[np.ix_(kept, kept)]
    global_phase = reduced[0, 0] / framed[0, 0]
    np.testing.assert_allclose(reduced, global_phase * framed, atol=TOLERANCE, rtol=0)
    np.testing.assert_allclose(value[np.ix_(~kept, kept)], 0, atol=TOLERANCE, rtol=0)
    k = integrated_energy[np.ix_(kept, kept)]
    low, one = basis[:, index[:2]].T
    energy = (np.vdot(one, k @ one) - np.vdot(low, k @ low)).real
    estimate = mode_energy(degrees, duty)
    direct = float(energy / estimate["physical_period_exchange_units"])
    expected = estimate["ordinary_energy_difference"]
    np.testing.assert_allclose(direct, expected, atol=TOLERANCE, rtol=0)
    return {
        "dimers": n,
        "relative_link_duty": duty,
        "full_binary_words": len(kept),
        "ordinary_mode_energy_from_full_scale_derivative": direct,
        "ordinary_mode_energy_from_contact_reduction": expected,
        "absolute_difference": abs(direct - expected),
    }


def run():
    _, degrees = verify.certify_route()
    duties = (1, 0.5)
    checks = [direct_check(degrees[: 2 * n], duty) for duty in duties for n in (2, 3, 4)]
    rows = [mode_energy(degrees[: 2 * n], duty) for duty in duties for n in (23, 45)]
    for row in rows:
        assert row["ordinary_energy_difference"] > row["light_cutoff_from_isolated_parent"]
        assert row["ordinary_energy_difference"] > SHORT_CALENDAR_CUTOFF
    bound = (
        HERE / "energy_audit.md",
        Path(__file__),
        Path(verify.__file__),
        Path(apparatus.__file__),
        Path(short_cycle.__file__),
    )
    return {
        "scope": "Computed lowest single-mode minus matched Floquet vacuum and an isolated parent reference",
        "sampling": "Finite operator comparison with no synthetic acquisition",
        "bound_sha256": {
            path.relative_to(ROOT).as_posix(): sha256(path.read_bytes()).hexdigest()
            for path in bound
        },
        "inherited_light_fraction": LIGHT_FRACTION,
        "original_short_calendar_cutoff_approximation": SHORT_CALENDAR_CUTOFF,
        "short_explicit_native_checks": checks,
        "long_contact_reductions": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Create a new exploratory receipt")
    args = parser.parse_args()
    path = HERE / "energy_audit.json"
    result = run()
    if args.write:
        with path.open("x") as sink:
            json.dump(result, sink, indent=2, allow_nan=False)
            sink.write("\n")
    else:
        verify.compare(json.loads(path.read_bytes()), result)
    for row in result["long_contact_reductions"]:
        print(
            f'{row["dimers"]} dimers at duty {row["relative_link_duty"]}: '
            f'ordinary mode energy {row["ordinary_energy_difference"]:.9f}, '
            f'parent-based light cutoff {row["light_cutoff_from_isolated_parent"]:.9f}.'
        )


if __name__ == "__main__":
    main()
