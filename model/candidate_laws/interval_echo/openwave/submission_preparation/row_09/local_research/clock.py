"""Clock calibration, complete diagonal Fourier instrument and phase-origin bounds."""

from math import asin, floor, pi, sqrt

import numpy as np
from scipy.linalg import expm, schur


BASE = 2048
MAXIMUM = 2**19
PHASE_ENCLOSURE = 3e-11
ERROR_PER_NATIVE_BLOCK = 2e-13
MARGIN_IN_BINS = 8


def spectrum(source, parent_clock, instrument):
    """Reconstruct the phase frame from the independent local pulse results."""
    tapes = source.microscopic["signed_pulse_calibration"]
    product = instrument.recurrence.signed_product
    intra = np.arctan2(-product(tapes["intra"][1]), product(tapes["intra"][0]))
    inter = np.arctan2(product(tapes["inter"][1]), product(tapes["inter"][0]))
    rotation = instrument.recurrence.heisenberg(source.n, intra, inter)
    discrepancy = float(np.linalg.norm(rotation - source.guide.r, 2))
    assert discrepancy < PHASE_ENCLOSURE / 4
    phases = np.sort(-np.angle(np.linalg.eigvals(rotation)))
    phases = phases[phases > 0]
    assert len(phases) == source.n and float(phases[-1]) < pi / 2
    np.testing.assert_allclose(phases, source.guide.phi, atol=PHASE_ENCLOSURE / 4, rtol=0)
    lower_cutoff, upper_cutoff = 0.1 * np.asarray(parent_clock["parent_phase_interval"])
    kept = (phases + PHASE_ENCLOSURE) < lower_cutoff
    bright = (phases - PHASE_ENCLOSURE) > upper_cutoff
    if not np.all(kept | bright):
        raise ValueError("Independent energy phase enclosure straddles the parent cutoff")
    bounds = {
        "recovered_signed_angles": [float(intra), float(inter)],
        "independent_phase_centers": phases,
        "enclosure_radius_radians": PHASE_ENCLOSURE,
        "reduced_rotation_operator_discrepancy": discrepancy,
        "light_count": int(sum(kept)),
        "lower_and_upper_parent_cutoff_phase": (float(lower_cutoff), float(upper_cutoff)),
    }
    bounds["ordinary_energy_standards"] = ordinary_calibration(
        source, bounds, instrument
    )
    if not np.allclose(phases, source.guide.phi, atol=PHASE_ENCLOSURE, rtol=0):
        raise ValueError("The native receiver identifies a different phase frame")
    return bounds


def all_mode_derivative(guide, duty, instrument):
    layers = instrument.short.energy_audit.short_cycle.layers
    a, b, ga, gb = layers(guide.n, (2 / 65) * duty, 1)
    np.testing.assert_allclose(b @ a, guide.r, atol=3e-14, rtol=0)
    derivative = gb @ b @ a + b @ ga @ a
    modes = guide.modes / sqrt(2)
    values = np.exp(-1j * guide.phi)
    return -np.imag(np.einsum("ij,ij->j", modes.conj(), derivative @ modes) / values)


def ordinary_calibration(source, enclosure, instrument):
    """Check the clock-phase band against actual integrated contact energies."""
    exact = all_mode_derivative(source.guide, source.duty, instrument) / source.cfg.period
    count = enclosure["light_count"]
    spectrum = enclosure["independent_phase_centers"]
    separations = np.minimum(
        np.r_[2 * spectrum[0], np.diff(spectrum)],
        np.r_[np.diff(spectrum), 2 * spectrum[-1]],
    )
    # For a normalized mode the reduced covariance variation has two axes.
    # Use the existing 4(n+1)*200 contact norm bound and the eigenpair error.
    residual = np.linalg.norm(
        source.guide.r @ source.guide.modes
        - source.guide.modes * np.exp(-1j * source.guide.phi), axis=0
    ) + 2e-13
    chord = 2 * np.sin(separations / 2) - 2 * residual
    radius = 4 * (source.n + 1) * 200 * residual / chord + 2e-10
    lower, upper = np.asarray(enclosure["lower_and_upper_parent_cutoff_phase"]) / source.cfg.period
    expected = (exact - radius > 0) & (exact + radius < lower)
    eligible = np.arange(source.n) < count
    if not np.array_equal(expected, eligible) or not np.all(exact[~eligible] - radius[~eligible] > upper):
        raise ValueError("Clock bands and ordinary contact-energy enclosures do not agree")
    np.testing.assert_allclose(
        exact[0], source.energy["ordinary_one_mode_minus_vacuum"], atol=3e-11, rtol=0
    )
    return {
        "ordinary_energy_intervals": np.column_stack((exact - radius, exact + radius)),
        "mode_chord_separations": chord,
        "period_in_native_exchange_units": source.cfg.period,
    }


def native_ordinary_oracle(instrument):
    """Compare every one-excitation energy to a full addressed matrix at length 3."""
    _, _, degrees, _ = instrument.calendar.geometry(3)
    recurrence = instrument.recurrence
    answer = {}
    for duty in (1.0, 0.5):
        cfg = instrument.calendar.calibrated(duty)
        _, _, derivative, _ = instrument.validate.small_native(cfg, degrees)
        words = np.asarray([list(np.binary_repr(i, width=8)) for i in range(256)])
        stock = (words[:, -2:] == "1").all(axis=1)
        stock &= (words[:, :6:2] != words[:, 1:6:2]).all(axis=1)
        op = derivative[np.ix_(stock, stock)]
        guide = instrument.apparatus.Guide(3, "native" if duty == 1 else "half")
        z_y = [recurrence.register_operator(3, j, a) for j in range(3)
               for a in (recurrence.Z, recurrence.Y)]
        annihilate = np.einsum("ri,rxy->ixy", guide.modes.conj() / 2, z_y)
        vac = np.eye(8, dtype=complex)
        for a in annihilate:
            vac = vac @ a @ a.conj().T
        corner = np.argmax(vac.diagonal().real)
        ground = vac[:, corner] / sqrt(vac[corner, corner].real)
        v = annihilate.conj().transpose(0, 2, 1) @ ground
        direct = np.einsum("ki,ki->k", v.conj(), v @ op.T).real - np.vdot(ground, op @ ground).real
        expected = all_mode_derivative(guide, duty, instrument)
        error = float(np.max(abs(direct - expected)))
        assert error < 3e-11, (duty, direct, expected)
        answer[format(duty, "g")] = {
            "physical_mode_contact_integrals": direct,
            "rotating_frame_contact_integrals": expected,
            "maximum_difference": error,
        }
    return answer


def plan(enclosure):
    phases, count = enclosure["independent_phase_centers"], enclosure["light_count"]
    cutoff = enclosure["lower_and_upper_parent_cutoff_phase"][0]
    if not 0 < count < len(phases):
        raise ValueError("Resolution planning requires a complete light and excluded phase band")
    bright_gap = float(phases[count] - cutoff - PHASE_ENCLOSURE)
    light_interior = min(phases[0], cutoff - phases[count - 1]) - PHASE_ENCLOSURE
    inner_gap = float(np.min(np.diff(phases[:count]))) if count > 1 else pi
    labels = BASE
    while labels <= MAXIMUM:
        step = 2 * pi / labels
        if (
            bright_gap >= MARGIN_IN_BINS * step
            and light_interior > step / 2
            and inner_gap > 2 * step + 2 * PHASE_ENCLOSURE
        ):
            return {
                "labels": labels,
                "certified_first_bright_gap": bright_gap,
                "certified_light_interior_margin": float(light_interior),
                "least_light_to_light_center_spacing": inner_gap,
            }
        labels *= 2
    raise ValueError("No centered or shifted complete clock meets the fixed timing budget")


def clock_error(n, labels):
    # Maximum summed delay across all four registers. Each refocused cycle
    # contains the intra pair, cross-link and parked end corrections, with
    # one amplitude bound per local elementary block. The inverse
    # propagation is paid as well.
    return 8 * (labels - 1) * (2 * n + 4) * ERROR_PER_NATIVE_BLOCK


def uniform_band(enclosure, guide, labels):
    """Worst phase-origin bound, valid at every common Fourier origin."""
    rule = plan(enclosure)
    assert labels >= rule["labels"]
    step = 2 * pi / labels
    gamma = rule["certified_first_bright_gap"]
    # sin(d/2) >= d/pi on the whole unaliased interval abs(d) <= pi.
    sigma = pi / (labels * gamma)
    off = min(1, sigma**4 * sqrt(1 + gamma / (7 * step)))
    count = enclosure["light_count"]
    receiver = abs(guide.receiver[:count])
    separation = rule["least_light_to_light_center_spacing"]
    cross = pi / (labels * (separation - step / 2 - 2 * PHASE_ENCLOSURE))
    light_min = (2 / pi)**4 * float(min(receiver))
    light_min -= sqrt(count - 1) * float(np.linalg.norm(receiver)) * cross**4
    return {
        "all_offsets_off_band_amplitude_bound": off,
        "all_offsets_light_amplitude_lower": max(0.0, light_min),
        "all_offsets_light_amplitude_upper": float(np.linalg.norm(receiver)),
        "all_offsets_nearest_bin_phase_error": step / 2,
        "full_controlled_clock_operator_allowance": clock_error(guide.n, labels),
    }


def fixed_readout(labels, origin, cutoff):
    step = 2 * pi / labels
    return np.asarray(
        [step * (j + origin) for j in range(0, floor(cutoff / step) + 1)
         if 0 < step * (j + origin) < cutoff]
    )


def odd_component(covariance, guide, instrument):
    """One-word amplitudes evaluated through one unoccupied Gaussian reference."""
    relative = np.eye(len(covariance)) - covariance @ guide.c
    _, values, adj = np.linalg.svd(relative)
    v = adj[-1]
    assert values[-2] < 3e-10
    # Relative normal form: every compulsory excited eigenmode occupies
    # two real directions. If there are three, no one-mode word survives.
    total = instrument.emitter.pure_overlap(
        guide.c, instrument.emitter.reflected(covariance, v)
    )
    return sqrt(max(0.0, min(1.0, total))) * (guide.modes.conj().T @ v)


class WideClock:
    """One native light and signed tail timing circuit, with all read refusals."""

    def __init__(self, source, width, labels, origin, cutoff, instrument):
        self.source, self.width, self.labels = source, width, labels
        self.instrument = instrument
        self.bins = fixed_readout(labels, origin, cutoff)
        guide = source.guide
        delay = instrument.apparatus.aperture
        self.ann = guide.receiver * delay(self.bins[:, None] - guide.phi, labels)
        create = guide.receiver.conj() * delay(self.bins[:, None] + guide.phi, labels)
        self.vectors = (self.ann @ guide.modes.conj().T + create @ guide.modes.T) / 2
        self.signed, self.signed_checks = {}, {}
        for q in (-2, 2):
            self.signed[q], self.signed_checks[str(q)] = self.signed_tail(q)
        self.phase_validation_error = instrument.check_native_aperture(
            source.cfg, source.mouths[width]["degrees_at_boundary"]
        )
        self.vacuum_oracle_error = 0.0

    def signed_tail(self, q):
        inst, n = self.instrument, self.width - 1
        x = sum(inst.release.local_pauli(n, j, "X") for j in range(n))
        z = [inst.release.local_pauli(n, j, "Z") for j in range(n)]
        zz = (-q / 2) * z[0] + sum(a @ b for a, b in zip(z[:-1], z[1:], strict=True))
        cfg = self.source.cfg
        u = expm(-1j * (65 / 4) * cfg.inter * zz) @ expm(1j * cfg.intra * x / 2)
        tri, basis = schur(u, output="complex")
        phase = -np.angle(tri.diagonal())
        order = np.argsort(phase)
        phase, basis = phase[order], basis[:, order]
        zref = basis.conj().T @ z[-1] @ basis
        gap = phase[None] - phase[:, None]
        delay = inst.apparatus.aperture
        layer = zref[None] * delay(self.bins[:, None, None] - gap, self.labels)
        ops = basis @ layer @ basis.conj().T
        first = next(j for j in range(1, len(phase)) if abs(zref[0, j]) > 1e-8)
        line = float(gap[0, first])
        snapped = float(self.bins[0]) if len(self.bins) == 1 else (
            self.bins[0] + 2 * pi / self.labels * round((line - self.bins[0]) / (2 * pi / self.labels))
        )
        coefficient = zref * delay(snapped - gap, self.labels)
        return ops, {
            "independent_signed_line_radians": line,
            "nearest_full_register_label_radians": float(snapped),
            "same_clock_positive_standard": float(np.linalg.norm(coefficient[:, first])**2),
            "actual_native_tail_operator_error": inst.check_signed_tail(
                cfg, self.source.degrees, self.width, q
            ),
        }

    def inspect(self, covariance, weight, parities):
        inst, cfg = self.instrument, self.source.cfg
        size = 2 * len(self.bins) + 1
        if covariance is None:
            assert weight < 3e-12
            return np.zeros((3, size))
        result = np.zeros((3, size))
        q0, neutral = inst.neutral_after(covariance, self.width, cfg.survival)
        neutral_mass = weight * q0
        contraction = np.eye(len(neutral)) - 1j * neutral
        yes = np.einsum("bi,bi->b", self.vectors.conj(), self.vectors @ contraction.T).real
        if parities == -1:
            guide = self.source.guide
            vac = abs(self.ann @ odd_component(neutral, guide, inst))**2
            for j in {0, len(vac) // 2, len(vac) - 1}:
                direct = inst.emitter.absorber(guide, self.bins[j] / guide.period)
                # The direct RER clock uses 2048 labels. At other sizes use
                # the same separately checked single-row Gaussian contraction.
                if self.labels != BASE:
                    a = self.ann[j]
                    norm = float(np.vdot(a, a).real)
                    v = (guide.modes @ (a.conj() / sqrt(norm))).real if norm > 0 else None
                    direct = self.vectors[j], norm, guide.c if v is None else inst.emitter.reflected(guide.c, v)
                check = inst.emitter.three_exits(neutral, direct, False)[0]
                self.vacuum_oracle_error = max(self.vacuum_oracle_error, abs(vac[j] - check))
                np.testing.assert_allclose(vac[j], check, atol=5e-10, rtol=0)
        else:
            vac = np.zeros(len(self.bins))
        result[1, :-1:2] = neutral_mass * vac
        result[1, 1:-1:2] = neutral_mass * (yes - vac)
        result[1, -1] = neutral_mass * (1 - yes.sum())
        for i, q in ((0, -2), (2, 2)):
            tail = inst.release.tail_stock(covariance, self.width, -q // 2)
            ops = self.signed[q]
            passed = np.einsum("bij,bji->b", ops @ tail, ops.conj().transpose(0, 2, 1)).real
            result[i, 1:-1:2] = weight * cfg.exchange**2 * passed
            result[i, -1] = weight * cfg.exchange**2 * (np.trace(tail).real - passed.sum())
        assert float(np.min(result)) > -9e-12
        np.testing.assert_allclose(result.sum(), weight, atol=9e-12, rtol=0)
        return result
