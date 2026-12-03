"""Read a parked charge through a neutral-quantum, frequency-selective transfer."""

from math import asin, log, pi, sqrt
from fractions import Fraction

import numpy as np
from scipy.linalg import expm

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA, VACANT, WEAK_DOWN
from ....electric import swap_term
from .charge_delivery import delivery_study
from .quiet_charge_phase import clock_interval


SEED = 2026120394
SHOTS = 1 << 18
CLOCK_SHOTS = 1 << 21
COUPLING = 1 / 8
HOLD = 12.
GRID_STEP = 1 / 1024
GAPS = np.arange(-1024, 1025) * GRID_STEP
PARK_SCAN = np.arange(-8, 9) / 8
BRIGHT_SCAN = 8 + np.arange(-7, 17) / 8
PARK_RESERVED = np.array([-.31, .17, .43])
BRIGHT_RESERVED = np.array([7.83, 8.23, 9.07, 9.29])


def line_law(frequency, difference, bright, *, common=0., coupling=COUPLING):
    """Three orthogonal dressed records. The one external link follows the stock."""
    f, delta = np.broadcast_arrays(frequency, difference)
    h = np.zeros((*f.shape, 3, 3))
    h[..., 0, 0] = f + common
    h[..., 1, 1] = h[..., 2, 2] = delta + common + (KAPPA + .5 if bright else 0)
    h[..., 1, 2] = h[..., 2, 1] = -.5 if bright else 0
    h[..., 0, 1] = h[..., 1, 0] = coupling
    energies, modes = np.linalg.eigh(h)
    phases = np.exp(-1j * HOLD * energies)
    wave = np.einsum("...ij,...j->...i", modes, phases * modes[..., 0, :])
    donor, entrance, spare = np.moveaxis(wave, -1, 0)
    p = np.stack((abs(donor) ** 2, abs(entrance + spare) ** 2 / 2,
                  abs(entrance - spare) ** 2 / 2), axis=-1)
    np.testing.assert_allclose(np.sum(p, axis=-1), 1, atol=2e-12)
    return p


def read_quantum_gaps(rng, settings):
    """An isolated neutral two-level pointer times its own signed gap at two holds."""
    records = []
    eps = sqrt(log(2 * (4 * len(settings)) / .005) / (2 * CLOCK_SHOTS))
    radii = []
    for f in settings:
        phases, errors, counts = [], [], []
        for t in (.25, 2.):
            ideal = np.array([np.cos(f * t), np.sin(f * t)])
            k = rng.binomial(CLOCK_SHOTS, (1 + ideal) / 2)
            z = complex(*(2 * k / CLOCK_SHOTS - 1))
            counts.append(k.tolist())
            phases.append(np.angle(z))
            errors.append(asin(2 * sqrt(2) * eps / abs(z)))
        coarse = phases[0] / .25
        # The slow read lies on the declared signed range [-1,11]. It fixes
        # the winding of the more precise two-unit read without its setting.
        assert max(abs(x) for x in (-1, 11)) * .25 + errors[0] < pi
        assert 2 * errors[0] / .25 + errors[1] < pi
        winding = round((2 * coarse - phases[1]) / (2 * pi))
        measured = (phases[1] + 2 * pi * winding) / 2
        rad = errors[1] / 2
        assert abs(measured - f) < rad
        records.append({"setting": f, "quarter_and_two_exposure_xy": counts, "measured_gap": measured})
        radii.append(rad)
    return records, max(radii)


def fit_bank(rng, scan, reserved, calibrated, freq_error, click_error, bright, injected):
    def read(settings):
        p = line_law(settings, injected, bright)
        np.testing.assert_allclose(line_law(settings, injected, bright, common=8), p,
                                   rtol=0, atol=3e-13)
        counts = np.array([rng.multinomial(SHOTS, row) for row in p])
        return counts

    fit_counts = read(scan)
    f = np.array([calibrated[v] for v in scan])
    table = line_law(f[:, None], GAPS[None, :], bright)
    residual = np.max(abs(table - fit_counts[:, None, :] / SHOTS), axis=(0, 2))
    # Duhamel gives 2*T operator-norm Lipschitz control of every projector
    # probability in either the signed neutral gap or the relative load energy.
    tolerance = click_error + 2 * HOLD * (freq_error + GRID_STEP / 2)
    admissible = GAPS[residual <= tolerance]
    assert len(admissible) and not np.any(np.diff(admissible) > 1.5 * GRID_STEP)
    interval = (admissible[0] - GRID_STEP / 2, admissible[-1] + GRID_STEP / 2)
    assert interval[0] <= injected <= interval[1]
    held_counts = read(reserved)
    held_frequency = np.array([calibrated[v] for v in reserved])
    held_laws = line_law(held_frequency[:, None], admissible[None, :], bright)
    low, high = held_laws.min(axis=1) - tolerance, held_laws.max(axis=1) + tolerance
    observed = held_counts / SHOTS
    assert np.all((observed >= low) & (observed <= high))
    return {"scan_settings": scan.tolist(), "scan_counts_donor_even_odd": fit_counts.tolist(),
            "reserved_settings": reserved.tolist(), "reserved_counts": held_counts.tolist(),
            "best_parked_absorber_minus_donor": GAPS[np.argmin(residual)],
            "simultaneous_99pc_gap_interval_on_declared_window": list(interval),
            "reserved_probability_lo_hi": np.stack([np.clip(low, 0, 1), np.clip(high, 0, 1)],
                                                    axis=-1).tolist()}


def absorber_study(archive=None):
    native = delivery_study(archive)
    both = [r for r in native["field_balance"] if r["circulation_thirds"] == "-3/2"]
    assert len(both) == 2 and all(r["field_change"] == "0" for r in both)
    donor = native["service_source_receiver"][1]
    arriving_port, departing_port = native["source_exit_receiver_arrival_mouths"]
    assert (arriving_port, departing_port) == (1, 2) and (0, 1) in CELL_SEAMS
    # Return the parked B charge to A. This is the exact dressing of the
    # commissioned detector's off-diagonal transition. Its inverse restores B.
    ab = swap_term(VACANT, WEAK_DOWN, Fraction(3, 2))
    ba = swap_term(WEAK_DOWN, VACANT, ab.flux)
    assert (ab.flux, ba.flux) == (-1.5, 1.5)
    assert ab.amplitude == ba.amplitude == 1
    assert native["source"]["formation_mouths"][0] == 10
    rng = np.random.default_rng(SEED)
    settings = np.unique(np.r_[PARK_SCAN, BRIGHT_SCAN, PARK_RESERVED, BRIGHT_RESERVED])
    quantum, frequency_error = read_quantum_gaps(rng, settings)
    calibration = {row["setting"]: row["measured_gap"] for row in quantum}
    # Include all measured population frequencies across the three scans and
    # all held-outs in one sampling event. The other half of alpha covers clocks.
    banks = 3 * (len(PARK_SCAN) + len(PARK_RESERVED)
                 + 2 * (len(BRIGHT_SCAN) + len(BRIGHT_RESERVED)))
    click_error = sqrt(log(2 * banks / .005) / (2 * SHOTS))
    trials = {}
    for label, bright, injection in (("parked_to_parked", False, 0.),
                                     ("parked_to_bright", True, 0.),
                                     ("absorber_only_control", True, .25)):
        trials[label] = fit_bank(rng, BRIGHT_SCAN if bright else PARK_SCAN,
                                 BRIGHT_RESERVED if bright else PARK_RESERVED,
                                 calibration, frequency_error, click_error, bright, injection)
    assert trials["absorber_only_control"]["simultaneous_99pc_gap_interval_on_declared_window"][0] > 0
    assert trials["parked_to_bright"]["simultaneous_99pc_gap_interval_on_declared_window"][1] < .25
    # Independent matrix exponential checks the analyzer basis and sign of the
    # energy balance on both native modes. Decoupling leaves the donor occupied.
    for f in (8., 9.):
        h = np.array([[f, COUPLING, 0.], [COUPLING, 8.5, -.5], [0., -.5, 8.5]])
        a, b, c = expm(-1j * HOLD * h)[:, 0]
        p = line_law(f, 0., True)
        np.testing.assert_allclose(p, [abs(a)**2, abs(b+c)**2/2, abs(b-c)**2/2], atol=5e-13)
        bare_gain = p @ [f, KAPPA, KAPPA + 1] - f
        switch_work = -2 * COUPLING * (a.conjugate() * b).real
        assert abs(bare_gain - switch_work) < 1e-12
        np.testing.assert_allclose(line_law(f, 0., True, coupling=0), [1, 0, 0], atol=1e-13)
    return {"source": native["source"], "parked_donor": donor,
            "absorber_owner": native["service_source_receiver"][0],
            "ports_donor_entrance_spare": [departing_port, arriving_port, 0],
            "balanced_outward_flux_donor_then_absorbed_charge_thirds": ["3/2", "-3/2"],
            "clock_appointments_neutral_calibrations_and_hold": [clock_interval(n) for n in (1, 8, 12)],
            "clock_scale": "Neutral gap calibration uses .25 exposure per appointment. "
                           "The absorption gate uses one exposure per appointment.",
            "trials_per_population_bank_given_tag": SHOTS, "trials_per_neutral_clock_bank": CLOCK_SHOTS,
            "seed": SEED, "gate_exposure": HOLD, "gate_coupling": COUPLING,
            "declared_relative_loading_window": [-1, 1],
            "bright_analyzer_native_eigenvalues_above_its_parked_charge": [KAPPA, KAPPA+1],
            "neutral_gap_readings": quantum, "signed_gap_simultaneous_halfwidth": frequency_error,
            "frequency_fit_scans": trials,
            "scope": "Commissioned coherent neutral-quantum absorber using the registered sharp "
                     "charge exchange and its compensating electric link. The two-site parked "
                     "scan and the bright scan read the loading difference between sites. Both ends of a "
                     "successful transfer carry the same total load. Adding eight to both bare "
                     "loading costs preserves all pointer probabilities. The neutral quantum "
                     "calibration fixes its own energy spacing. The absorber's absolute charge "
                     "loading cost still requires a separate identification."}
