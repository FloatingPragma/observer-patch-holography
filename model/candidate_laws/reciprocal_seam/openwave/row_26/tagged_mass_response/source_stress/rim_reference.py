"""Calibrate a dephased weak-seam reference and replay the preparation at the echo outlet."""

import argparse
from fractions import Fraction as Q
import json
from math import acos, atanh, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .. import rim_optics as rim

HERE = Path(__file__).resolve().parent
N = 2**32
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
IDENTITY = np.eye(2)


def chamber(stocks, flux, rng):
    left, right = stocks
    forward = rim.swap_term(left, right, flux)
    reverse = rim.swap_term(forward.left, forward.right, forward.flux)
    assert (reverse.left, reverse.right, reverse.flux, reverse.amplitude) == (
        *stocks,
        flux,
        1,
    )
    # Source orientation is the first basis word; only this seam is booked.
    energies = np.array([flux**2, forward.flux**2]) / 18
    H = np.diag(energies) + (IDENTITY - X) / 2
    gap = np.diff(np.linalg.eigvalsh(H)).item()
    low = int(np.argmin(energies))
    diff = abs(energies[0] - energies[1])
    beta = 2 * atanh(diff / gap) / gap
    u = 1 / 2
    rho = np.diag(IDENTITY[low])
    detector = 1 - low

    def evolve(r, dwell):
        unitary = expm(-1j * dwell * H)
        return unitary @ r @ unitary.conj().T

    # Family of 2 gap-probe odds + 6 state-tomography odds per booking;
    # both bookings are included in one 99% union bound.
    eps = sqrt(log(2 * 2 * 8 / 0.01) / (2 * N))
    gaps = []
    for dwell in [u, 2 * u]:
        p = evolve(rho, dwell)[detector, detector].real
        gaps.append(int(rng.binomial(N, p)))
    p, q = (k / N for k in gaps)

    def from_ratio(ratio):
        return 2 * acos(sqrt(ratio)) / u

    lo, hi = (
        from_ratio((q + eps) / (4 * (p - eps))),
        from_ratio((q - eps) / (4 * (p + eps))),
    )
    est = from_ratio(q / (4 * p))
    assert lo < gap < hi and gap * 2 * u < pi
    results = []
    for initial in [low, 1 - low]:
        opening = np.diag(IDENTITY[initial])
        reference = (opening + evolve(opening, pi / est)) / 2
        counts, components = [], []
        for op in (X, Y, Z):
            born = np.trace(reference @ (IDENTITY + op) / 2).real
            count = int(rng.binomial(N, born))
            counts.append(count)
            components.append(2 * count / N - 1)
        observed = (
            IDENTITY + sum(x * op for x, op in zip(components, (X, Y, Z), strict=True))
        ) / 2
        vals, vecs = np.linalg.eigh(observed)
        delta = sqrt(3) * eps  # each Bloch component is accurate to 2*eps
        delta += pi * max(abs(v / est - 1) for v in (lo, hi)) / 4
        # A half/zero mixture misses the ideal Bloch half-turn by <= |phase error|/4
        # in operator norm. This includes the measured gap calibration.
        common_floor = vals[0] - delta
        assert common_floor > 0
        err = 2 * delta / common_floor
        K = (vecs * -np.log(vals)) @ vecs.conj().T
        scale = beta if initial == low else -beta
        # Independent exact half-turn. Check the operator identity itself,
        # which covers every traceless perturbation of this booked interface.
        ideal = (opening + evolve(opening, pi / gap)) / 2
        gibbs = expm(-scale * H)
        assert np.max(abs(ideal - gibbs / np.trace(gibbs))) < 1e-14
        sensitivities = []
        for name, difference in [
            ("swap_minus_original", -Z),
            ("even_minus_odd", X),
            ("positive_minus_negative_quadrature", Y),
        ]:
            energy = np.trace(H @ difference).real
            expected = scale * energy
            slope = np.trace(K @ difference).real
            assert abs(slope - expected) <= err
            sensitivities.append(
                dict(
                    panel=name,
                    energy_difference=round(float(energy), 12),
                    predicted_modular_slope=round(float(expected), 12),
                    measured_modular_slope_99=[
                        np.floor((slope - err) * 1e5) / 1e5,
                        np.ceil((slope + err) * 1e5) / 1e5,
                    ],
                )
            )
        results.append(
            dict(
                initial=["original", "swapped"][initial],
                beta_per_contact_unit=scale,
                plus_counts_X_Y_Z=counts,
                phase_resolved_tests=sensitivities,
            )
        )
    return dict(
        opening_stocks=stocks,
        opening_and_swapped_flux=[flux, forward.flux],
        electric_difference=str(Q(forward.flux**2 - flux**2, 18)),
        bare_booked_exchange_gain=1,
        ideal_gap=gap,
        shots_per_setting=N,
        sharp_transfer_counts=gaps,
        calibration_exposures=[u, 2 * u],
        gap_interval_99=[lo, hi],
        measured_half_turn=pi / est,
        references=results,
    )


def run():
    faces, field, primary, _ = rim.load_faces()

    def directed(edge):
        return field[tuple(sorted(edge))] * (1 if edge[0] < edge[1] else -1)

    rng = np.random.default_rng(2026120917)
    result = {}
    for name, edge, stocks in [
        ("source", rim.SOURCE, (4, 5)),
        ("echo_outlet", rim.LAUNCH, (1, 4)),
    ]:
        result[name] = dict(
            rows=edge,
            owners=[primary[str(u)] for u in edge],
            **chamber(stocks, directed(edge), rng),
        )
    assert result["source"]["electric_difference"] == "-1/2"
    assert result["echo_outlet"]["electric_difference"] == "1/18"
    return dict(
        release=rim.RELEASE,
        run=rim.RUN,
        manifest_sha256=rim.MANIFEST,
        component=79044077650042,
        faces=faces,
        seed=2026120917,
        bookings=result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    target = HERE / "rim-reference.json"
    if args.verify:
        assert target.read_text() == receipt
    else:
        target.write_text(receipt)
    print(
        "Verified the source and echo-outlet modular references and both sign controls."
    )
