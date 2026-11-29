"""Independent literal local label measurements, rational two-copy effect and primary-calibration budget."""

import argparse
from fractions import Fraction
import json
import math

import numpy as np

from experiment import BANK, HERE, candidate, paths, registrations, save


def local_read(rho, frames, rng):
    probs = []
    for frame in frames:
        pair = []
        for use in (frame, frame.conj()):
            vectors = np.vstack((use, np.zeros((3, 3))))
            effects = [np.outer(b, b.conj()) for b in vectors.T]
            prob = np.array([candidate.probability(rho, P) for P in effects])
            assert np.min(prob) > -1e-12
            pair.append(np.maximum(prob, 0) / np.maximum(prob, 0).sum())
        probs.append(pair)
    chosen = np.bincount(rng.integers(0, 4, BANK), minlength=4)
    counts = np.zeros((4, 3, 3), dtype=int)
    for k, n in enumerate(chosen):
        a = rng.choice(3, n, p=probs[k][0])
        b = rng.choice(3, n, p=probs[k][1])
        np.add.at(counts[k], (a, b), 1)
    return counts


def exact_design():
    # Represent a+bω, ω²=−1−ω. Products of rank-one Fourier projectors
    # use two powers of 1/3; phases are exact integer exponents modulo 3.
    roots = ((1, 0), (0, 1), (-1, -1))

    def delta(i, j):
        return int(i == j)

    for i, k, j, ell in np.ndindex(3, 3, 3, 3):
        real = 9 * int(i == j == k == ell)
        imag = 0
        for a in range(3):
            for b in range(3):
                power = a * (i * i - j * j - k * k + ell * ell) + b * (i - j - k + ell)
                x, y = roots[power % 3]
                real += x
                imag += y
        assert (Fraction(real, 9), imag) == (
            delta(i, j) * delta(k, ell) + delta(i, k) * delta(j, ell),
            0,
        )


def audit():
    exact_design()
    frames, modes, _ = registrations()
    seed = 19190403
    rng = np.random.default_rng(seed)
    swap = np.eye(36).reshape(6, 6, 6, 6).transpose(1, 0, 2, 3).reshape(36, 36)
    minus = (np.eye(36) - swap) / 2
    other = np.diag([0, 0, 0, 1, 0, 0]).astype(complex)
    operations = {}
    for sequence in paths():
        for a, b in sequence:
            for bit in (0, 1):
                operations[(a, b, bit)] = candidate.seam_kraus(
                    (a, b), math.sqrt(2) * bit
                )
    counters = np.zeros((2, 3, 4, 3, 3), dtype=int)
    cls = np.zeros((2, 3, 2), dtype=int)
    services = 0
    worst = 0.0
    for end, sequence in enumerate(paths()):
        for line in range(3):
            stock = np.r_[modes[:, line], np.zeros(3)]
            for _ in range(40):
                density = np.outer(stock, stock.conj())
                tag = stock.copy()
                for _ in range(32):
                    for a, b in sequence:
                        # Orthogonal sectors are invariant. Checking the two-stock
                        # booked sign at every service also tests the compression.
                        q = candidate.probability(np.kron(density, other), minus)
                        worst = max(worst, abs(q - 0.5))
                        bit = int(rng.random() < q)
                        ops = operations[a, b, bit]
                        density = candidate.channel(ops, density)
                        tag = ops[0] @ tag
                        services += 1
                assert np.max(abs(density - np.outer(tag, tag.conj()))) < 1e-12
                counts = local_read(density, frames, rng)
                agree = int(sum(np.trace(m) for m in counts))
                counters[end, line] += counts
                cls[end, line, int(agree > 192)] += 1
    assert worst < 3e-12
    for end in range(2):
        for line in range(3):
            assert cls[end, line, int(line == 1)] == 40
    prior = json.loads(
        (HERE.parent.parent / "native_signal/cap-meter.json").read_bytes()
    )
    raw = json.loads((HERE / "polarization-records.json").read_bytes())
    lo, hi = raw["labs"][1]["contrasts"]["32"]["native"]["tagged"][1:]
    err = 4 * math.exp(-16)
    # Multiply the observed difference in tagged fraction by the independently
    # measured earlier zero-energy word coefficient including its full interval.
    a, b = sorted(-x for x in prior["residual_interval"])
    conf = [a * (lo / math.log(2) - err), b * (hi / math.log(2) + err)]
    return dict(
        seed=seed,
        literal_services=services,
        largest_opposite_sign_departure=worst,
        actual_two_projective_outcome_counts=counters.tolist(),
        classification=cls.tolist(),
        independent_calibration_joint_coverage_at_least=0.98,
        held_transported_charge_in_nats_with_calibration=conf,
    )


if __name__ == "__main__":
    c = argparse.ArgumentParser(description=__doc__)
    c.add_argument("--write", action="store_true")
    data = audit()
    save("literal-and-calibrated.json", data, c.parse_args().write)
    print(
        "Literal native services",
        data["literal_services"],
        "transferred charge calibrated interval",
        data["held_transported_charge_in_nats_with_calibration"],
    )
