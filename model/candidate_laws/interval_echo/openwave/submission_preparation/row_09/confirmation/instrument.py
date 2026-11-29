"""Native short-calendar source, signed apertures and joint receiver laws."""

from functools import cache
from itertools import product
from math import atan2, pi, sqrt

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.interval_echo.openwave.row_09_neutral.critical_emission import (
    apparatus,
    emitter,
)
from model.candidate_laws.interval_echo.openwave.row_09_neutral.critical_emission.charge_current import (
    measure as electric,
)
from model.candidate_laws.interval_echo.openwave.row_09_neutral.critical_emission.charge_open_tag import (
    measure as charge,
)
from model.candidate_laws.interval_echo.openwave.row_09_neutral.critical_emission.link_aperture import (
    measure as release,
)
from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo import (
    recurrence,
    verify,
)
from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo.short import (
    calendar,
    far,
    measure as short,
    parity,
    validate,
)


CHARGES = (-2, 0, 2)
EXCHANGE = (1, -1)
OUTCOMES = ("clock_and_vacuum", "clock_and_nonvacuum", "clock_refusal")
ARM = {
    "excited_parent": ("parent", False),
    "cold_parent": ("sham", False),
    "cut_restored_at_detector": ("parent", True),
    "injected_bath_on_cut": ("packet", True),
}
READS = {
    "both": (EXCHANGE, EXCHANGE),
    "parent_only": (EXCHANGE, (None,)),
    "far_only": ((None,), EXCHANGE),
    "neither": ((None,), (None,)),
}
ROUNDING_AMPLITUDE = 4e-10
PHASE_REFERENCE_LABELS = 2048


def antecedent_phase(n):
    ratio = 2 / 65
    tick = 1 / 8
    grid = 256
    return tick * (1 + ratio) * round(grid * pi / ((2 * n + 1) * (1 + ratio))) / grid


def geometry(n):
    """Address-only enrollment. This function opens no flight or filter."""
    board, rails, degrees, pins = calendar.geometry(n)
    mouths = {}
    failures = {}
    for width in (2, 3):
        try:
            packet = release.apertures(board, rails, width)
            if any(
                set(m["pointer_ports"]) & set(pins)
                for m in packet["pointer_routes"].values()
            ):
                raise ValueError("Charge pointer and parked end standard share a port")
            physical = electric.instrument_ports(
                board, packet, list(rails) + list(pins)
            )
            if set(physical["source_dimer"] + [physical["station"]]) & set(pins):
                raise ValueError("External probe and parked end standard share a port")
            split = len(rails) - 2 * width
            mouths[width] = dict(
                aperture=packet,
                probe=physical,
                degrees_at_boundary=degrees[split - 1 : split + 1],
            )
        except (AssertionError, ValueError) as error:
            failures[str(width)] = str(error) or "Native mouth enrollment was refused"
    return board, rails, degrees, pins, mouths, failures


@cache
def native_calibrations(duty):
    physical = calendar.calibrated(duty)
    parent_phase, angles, microscopic = validate.check(physical)
    exchange_meter = far.exchange_instrument(physical, 6)
    return physical, parent_phase, angles, microscopic, exchange_meter


@cache
def charge_references():
    exact_pointer = charge.pointer_columns()
    probe = {}
    oracle = {}
    for dwell in electric.DWELLS:
        oracle[str(dwell)] = electric.native_boundary_oracle(dwell)
        for strength in (8, 0):
            coeff = electric.contact_calibration(dwell, strength)
            if strength == 0:
                # Binary flight keeps (load-1)^2=1 on every aperture rail,
                # so the changed source's common phase is constant there.
                assert coeff == 0.5
            probe[str(dwell), strength] = {
                q: electric.exits(q, dwell, coeff) for q in CHARGES
            }
    return exact_pointer, probe, oracle


def check_native_aperture(cfg, degrees):
    """Local full rail-word replacement, in both physical degree orders."""
    h = verify.blank(degrees)

    def wait(t):
        return np.diag(verify.private_wait(degrees, t))

    native_half = expm(-0.5j * cfg.inter * h)
    guarded = wait(cfg.wait) @ native_half @ wait(cfg.wait) @ native_half
    active = (
        wait(2 * cfg.wait - cfg.open_wait)
        @ expm(-1j * cfg.inter * h)
        @ wait(cfg.open_wait)
    )
    mixed = np.eye(4, dtype=complex)
    mixed[1:3, 1:3] = [
        [cfg.survival, -1j * cfg.exchange],
        [-1j * cfg.exchange, cfg.survival],
    ]
    residual = float(np.linalg.norm(active - mixed @ guarded, 2))
    assert residual <= cfg.open_error + calendar.TOLERANCE
    direct_transfer = abs(active[1, 2]) ** 2
    np.testing.assert_allclose(direct_transfer, cfg.exchange**2, atol=3e-14, rtol=0)
    return {"whole_column_error": residual, "physical_transfer": float(direct_transfer)}


def check_signed_tail(cfg, degrees, width, q):
    """Native tail period after a signed aperture fixes its inner neighbour."""
    dimer_count = width - 1
    rails = degrees[-2 * width :]
    start = (int(q > 0),) * 2
    words = np.array(
        [
            (*start, *(v for bit in row for v in (1 - bit, bit)))
            for row in product(range(2), repeat=dimer_count)
        ]
    )
    rotation = np.ones((1, 1), complex)
    for j in range(1, width):
        local = verify.blank(rails[2 * j : 2 * j + 2])
        on_amount_two = local[np.ix_((2, 1), (2, 1))]
        rotation = np.kron(rotation, expm(-1j * cfg.intra * on_amount_two))
    diag = np.ones(len(words), complex)
    for j in range(width - 1):
        pair_degrees = rails[2 * j + 1 : 2 * j + 3]
        h = verify.blank(pair_degrees)
        hhalf = expm(-0.5j * cfg.inter * h)
        w = np.diag(verify.private_wait(pair_degrees, cfg.wait))
        link = w @ hhalf @ w @ hhalf
        ix = 2 * words[:, 2 * j + 1] + words[:, 2 * j + 2]
        diag *= np.diag(link)[ix]
        np.testing.assert_allclose(link, np.diag(np.diag(link)), atol=3e-13, rtol=0)
    # Only the two exposed outer rails are absent from the internal link layer.
    # The inner one is fixed. The far end correction restores the other.
    diag *= cfg.g ** words[:, -1]
    native = diag[:, None] * rotation

    z = [release.local_pauli(dimer_count, i, "Z") for i in range(dimer_count)]
    x = sum(release.local_pauli(dimer_count, i, "X") for i in range(dimer_count))
    boundary = -q // 2 * z[0]
    links = boundary + sum(a @ b for a, b in zip(z[:-1], z[1:], strict=True))
    intended = expm(-0.5j * calendar.ORDERING * cfg.inter * links) @ expm(
        0.5j * cfg.intra * x
    )
    anchor = np.unravel_index(np.argmax(abs(intended)), intended.shape)
    factor = native[anchor] / intended[anchor]
    np.testing.assert_allclose(native, factor * intended, atol=2e-12, rtol=0)
    return float(np.linalg.norm(native - factor * intended, 2))


def neutral_after(covariance, width, survival):
    """Exact probability and pure covariance after the nominal zero-charge filter."""
    n = len(covariance) // 2
    a = 2 * (n - width) - 1
    b = a + 1
    w = charge.contract(covariance)
    k0, k1 = (1 + survival) / 2, (survival - 1) / 2
    flip = np.ones(2 * n)
    flip[[a, b]] = -1
    mixed = 1j * (w[a, b] * w - np.outer(w[a], w[b]) + np.outer(w[b], w[a]))
    normalization = k0 * k0 + k1 * k1 + 2 * k0 * k1 * covariance[a, b]
    kept = (
        k0 * k0 * w
        + k1 * k1 * (flip[:, None] * w * flip[None, :])
        + k0 * k1 * (mixed + mixed.conj().T)
    ) / normalization
    # The filter is proportional to an exponential of a Majorana bilinear.
    result = -kept.imag
    np.testing.assert_allclose(kept.real, np.eye(2 * n), atol=4e-12, rtol=0)
    np.testing.assert_allclose(result @ result, -np.eye(2 * n), atol=4e-11, rtol=0)
    return float(normalization), result


def product_bath(n):
    covariance = np.zeros((2 * n, 2 * n))
    left = np.arange(0, 2 * n, 2)
    covariance[left, left + 1] = 1
    covariance[left + 1, left] = -1
    return covariance


def source_law(guide, bath, prepared_bath, stock, kind, cut, periods, packet_site):
    if stock == "connected_bath_with_first_link_cut":
        incoming = parity.start_covariance(bath, kind, packet_site)
    elif stock == "isolated_exchange_product":
        incoming = prepared_bath.copy()
        if kind == "parent":
            incoming = emitter.reflected(incoming, np.eye(2 * bath.n)[0])
        elif kind == "packet":
            flips = np.r_[
                np.ones(2 * packet_site + 1), -np.ones(2 * (bath.n - packet_site) - 1)
            ]
            incoming *= flips[:, None] * flips[None, :]
    else:
        raise ValueError(f"Unknown stock {stock}")
    required = 1 if kind == "sham" else -1
    assert parity.orientation_parity(incoming) == required
    elapsed = np.linalg.matrix_power(bath.r if cut else guide.r, periods)
    after = elapsed @ incoming @ elapsed.T
    assert parity.orientation_parity(after) == required
    return incoming, after, required


class ShortSource:
    """Shared exact preparation and clock for either physical aperture."""

    def __init__(self, n, duty, geom):
        self.n = n
        self.duty = duty
        self.board, self.rails, self.degrees, self.pins, self.mouths, self.refusals = (
            geom
        )
        (
            self.cfg,
            self.parent_phase,
            self.angles,
            self.microscopic,
            self.exchange_meter,
        ) = native_calibrations(duty)
        drive = "native" if duty == 1 else "half"
        self.guide = apparatus.Guide(n, drive, 1)
        self.bath = apparatus.Guide(n, drive, 0)
        self.prepared_bath = product_bath(n)
        self.pulse = parity.source_pulse(
            self.board, self.rails, self.degrees, self.pins
        )
        self.analyzer = parity.analyzer(
            self.guide, self.rails, self.degrees, self.board
        )
        self.preparation = parity.analyzer(
            self.bath, self.rails, self.degrees, self.board
        )
        self.energy = short.ordinary_mode(
            self.degrees, duty, self.cfg, self.parent_phase
        )
        pointers, _, _ = charge_references()
        self.balance = charge.charge_support(n, pointers)

    def mount(self, width, label, parent_cutoff, quoted_phases=None):
        return Receiver(self, width, label, parent_cutoff, quoted_phases)

    def source_metadata(self):
        return {
            "dimer_rails": self.rails,
            "pinned_reference_rails": self.pins,
            "full_period_exchange_units": self.cfg.period,
            "phase_controls": self.angles,
            "parent_launch": self.pulse,
            "complete_native_vacuum_and_planted_modes": self.analyzer,
            "calibrated_reservoir_and_its_inverse": self.preparation,
            "independent_regional_balance_checks": self.balance,
            "native_parent_and_period_bench": self.microscopic,
            "native_far_exchange_instrument": self.exchange_meter,
            "ordinary_mode_energy": self.energy,
        }


class Receiver:
    """Nominal branch law plus the physically checked perturbation allowance."""

    def __init__(self, source, width, label, parent_cutoff, quoted_phases):
        self.source = source
        self.width = width
        self.label = label
        self.threshold = parent_cutoff
        guide = source.guide
        self.q_phases = [float(x) for x in guide.phi if 0 < x < parent_cutoff]
        self.light_clock = emitter.absorber(guide, label / guide.period)
        self.ann = guide.receiver * apparatus.aperture(
            label - guide.phi, charge.CLOCK_LABELS
        )
        self.bright = float(np.linalg.norm(self.ann[guide.phi >= parent_cutoff]))
        self.light_strength = float(np.linalg.norm(self.ann[guide.phi < parent_cutoff]))
        self.physical = check_native_aperture(
            source.cfg, source.mouths[width]["degrees_at_boundary"]
        )
        self.signed = {}
        for q in (-2, 2):
            clock, standard = release.frozen_neighbor_clock(
                width, -q // 2, source.cfg.inter, label
            )
            if quoted_phases is not None:
                np.testing.assert_allclose(
                    standard["positive_signed_line"]
                    * (source.cfg.intra + source.cfg.inter),
                    quoted_phases[q],
                    atol=1e-12,
                    rtol=0,
                )
            standard["actual_phase_frequency_per_exchange_unit"] = (
                standard["positive_signed_line"]
                * (source.cfg.intra + source.cfg.inter)
                / source.cfg.period
            )
            standard["native_tail_operator_error"] = check_signed_tail(
                source.cfg, source.degrees, width, q
            )
            self.signed[q] = clock, standard

    def allowance(self, cut, periods, stock):
        s = self.source
        prepare = (
            0.0
            if stock == "isolated_exchange_product"
            else (s.preparation["inverse_operator_rounding_allowance"])
        )
        return (
            prepare
            + ROUNDING_AMPLITUDE
            + s.cfg.open_error
            + s.exchange_meter["largest_projector_difference"]
            + s.analyzer["forward_operator_rounding_allowance"]
            + (2 * periods * abs(atan2(s.cfg.g.imag, s.cfg.g.real)) if cut else 0.0)
        )

    def observe(self, covariance, weight, parity_value):
        """Decode charge, clock and complete vacuum complements."""
        result = np.zeros((len(CHARGES), len(OUTCOMES)))
        if covariance is None:
            assert weight < 3e-12
            return result
        cfg = self.source.cfg
        q0, stock = neutral_after(covariance, self.width, cfg.survival)
        assert parity.orientation_parity(stock) == parity_value
        absorbed = emitter.three_exits(stock, self.light_clock, parity_value == 1)
        result[1] = weight * q0 * absorbed
        for i, q in ((0, -2), (2, 2)):
            clock = self.signed[q][0]
            state = release.tail_stock(covariance, self.width, -q // 2)
            with_clock = float(np.trace(clock @ state @ clock.conj().T).real)
            # The vacuum analyzer returns the ordinary balanced word.
            # Signed dimers remain saturated throughout its restored steps.
            result[i] = (
                weight
                * cfg.exchange**2
                * np.array([0.0, with_clock, np.trace(state).real - with_clock])
            )
        np.testing.assert_allclose(result.sum(), weight, atol=6e-12, rtol=0)
        assert min(result.flatten()) > -3e-12
        return result

    def arm(self, name, periods, stock):
        kind, cut = ARM[name]
        s = self.source
        start, held, parity_value = source_law(
            s.guide,
            s.bath,
            s.prepared_bath,
            stock,
            kind,
            cut,
            periods,
            s.pulse["packet_site"],
        )
        allowance = self.allowance(cut, periods, stock)
        rows = {}
        for measure, (p_signs, f_signs) in READS.items():
            q_law = np.zeros((len(p_signs), len(f_signs), 3, 3))
            for i, p_sign in enumerate(p_signs):
                pp, parent = far.read_exchange(held, 0, p_sign)
                for j, sign in enumerate(f_signs):
                    pf, final = far.read_exchange(parent, s.n - 1, sign)
                    q_law[i, j] = self.observe(final, pp * pf, parity_value)
            np.testing.assert_allclose(q_law.sum(), 1, atol=6e-12, rtol=0)
            rows[measure] = q_law
        exchange_ends = [float((1 + c[-2, -1]) / 2) for c in (start, held)]
        p_start = float((1 + start[0, 1]) / 2)
        expected_launch = -1 if kind == "parent" else 1
        witness_probability, _ = far.read_exchange(start, 0, expected_launch)
        assert abs(witness_probability - 1) < 3e-13
        return rows, {
            "preparation": stock,
            "initial_parent_exchange_record": {
                "accepted_sign": expected_launch,
                "x_plus_and_minus_model_centers": [p_start, 1 - p_start],
                "source_refusal": "Zero on the exact isolated native launch word",
                "physical_scope": "Initial X read preserves its calibrated exact input",
            },
            "orientation_parity_at_launch_and_aperture": parity_value,
            "distant_exchange_plus_at_launch_and_aperture": exchange_ends,
            "physical_hilbert_amplitude_allowance": allowance,
        }

    def metadata(self):
        return {
            "width": self.width,
            "geometry": self.source.mouths[self.width],
            "native_opening": self.physical,
            "positive_calibrated_phase_lines_below_threshold": self.q_phases,
            "clock_label_radians": self.label,
            "certified_off_light_one_mode_annihilator_bound": self.bright,
            "certified_light_annihilator_norm": self.light_strength,
            "zero_charge_opening_amplitude_allowance": 1 - self.source.cfg.survival,
            "signed_clock_standards": {str(q): x[1] for q, x in self.signed.items()},
        }


def no_light_bound(variance, parent_far_weight, aperture, allowance):
    """Amplitude budget for a clock-vacuum read without a prior light mode."""
    bright = aperture["certified_off_light_one_mode_annihilator_bound"]
    opening = aperture["zero_charge_opening_amplitude_allowance"]
    # The clock followed by the exact vacuum projection is a contraction.
    pad = sqrt(parent_far_weight[1]) * (bright + opening) + allowance
    return [
        max(0.0, sqrt(variance[0]) - pad) ** 2,
        min(1.0, (sqrt(variance[1]) + pad) ** 2),
    ]


def independent_ground_and_vacuum_check():
    """Full five-dimer orientation matrix witnesses both open apertures."""
    n = 5
    g = apparatus.Guide(n, "native", 1)
    z = recurrence.Z
    y = recurrence.Y
    identities = np.eye(2**n, dtype=complex)
    strings = [
        recurrence.register_operator(n, j, kind)
        for j, kind in product(range(n), (z, y))
    ]
    annihilate = np.einsum("ri,rxy->ixy", g.modes.conj() / 2, strings)
    vacuum = identities.copy()
    for op in annihilate:
        vacuum = vacuum @ op @ op.conj().T
    corner = int(np.argmax(vacuum.diagonal().real))
    ground = vacuum[:, corner] / sqrt(vacuum[corner, corner].real)
    selected = annihilate[0].conj().T @ ground
    covariance = emitter.reflected(g.c, g.modes[:, 0].real)
    output = {}
    for width in (2, 3):
        a = 2 * (n - width) - 1
        s = 1j * strings[a] @ strings[a + 1]
        c = calendar.calibrated(1).survival
        projected = ((1 + c) * identities + (c - 1) * s) @ selected / 2
        weight, kept = neutral_after(covariance, width, c)
        np.testing.assert_allclose(weight, np.vdot(projected, projected), atol=2e-12)
        label = g.phi[0]
        two = emitter.absorber(g, label / g.period)
        vector = two[0]
        read = np.einsum("i,ijk->jk", vector, strings)
        expected = [
            abs(np.vdot(ground, read @ projected)) ** 2,
            np.linalg.norm(read @ projected) ** 2,
        ]
        predicted = emitter.three_exits(kept, two, False) * weight
        np.testing.assert_allclose(
            expected, [predicted[0], predicted[:2].sum()], atol=2e-12, rtol=0
        )
        output[str(width)] = {
            "joint_vacuum_and_all_clock_error": float(
                np.max(abs(np.asarray(expected) - [predicted[0], predicted[:2].sum()]))
            ),
            "native_orientation_word_count": len(vacuum),
        }
    return output
