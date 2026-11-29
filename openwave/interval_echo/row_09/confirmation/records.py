"""Count custody and finite inference on the measured receiver alphabet."""

from math import asin, atan2, hypot, pi, sqrt

import numpy as np
from scipy.special import betaincinv

import instrument as native


SHOTS = 2**32
FAMILY_LIMIT = 400_000
ALPHA = 0.01
BINOMIAL_TAIL = ALPHA / (2 * FAMILY_LIMIT)
GRID = 2**48
PROBABILITY_ALLOWANCE = 2e-11
VACUUM = 0
ZERO_CHARGE = 1
IN_PHASE_RETURN = 0


def clopper_pearson(k, total=SHOTS):
    return [
        float(betaincinv(k, total - k + 1, BINOMIAL_TAIL)) if k else 0.0,
        float(betaincinv(k + 1, total - k, 1 - BINOMIAL_TAIL)) if k < total else 1.0,
    ]


def sampling_grid(raw):
    law = np.asarray(raw, float)
    flat = law.ravel()
    assert abs(float(flat.sum()) - 1) < PROBABILITY_ALLOWANCE
    assert min(flat) > -PROBABILITY_ALLOWANCE
    integer = np.rint(np.maximum(0, flat) * GRID).astype(np.int64)
    index = int(np.argmax(integer))
    integer[index] += GRID - int(integer.sum())
    sampling = integer / GRID
    error = float(np.sum(np.abs(sampling - flat)))
    assert min(integer) >= 0 and error < PROBABILITY_ALLOWANCE
    return sampling, error


def draw(raw, rng):
    """Preserve signed roundoff audit separately from the nonnegative draw law."""
    law = np.asarray(raw, float)
    sampling, error = sampling_grid(law)
    count = rng.multinomial(SHOTS, sampling)
    assert count.sum() == SHOTS
    return {
        "computed_probability_centers": law.tolist(),
        "counts_from_algebraic_law": count.reshape(law.shape).tolist(),
        "signed_roundoff_and_probability_difference_l1": error,
    }


def validate_bank(bank, shape):
    law = np.asarray(bank["computed_probability_centers"])
    counts = np.asarray(bank["counts_from_algebraic_law"])
    assert law.shape == counts.shape == shape
    assert (
        np.issubdtype(counts.dtype, np.integer)
        and counts.min() >= 0
        and counts.sum() == SHOTS
    )
    sampling, err = sampling_grid(law)
    assert abs(err - bank["signed_roundoff_and_probability_difference_l1"]) < 1e-16
    assert not np.any((sampling == 0) & (counts.ravel() != 0))


def recover_clock(rows):
    holds = 2 ** np.arange(11)
    assert len(rows) == 2 * len(holds)
    counts = np.array([record["counts_from_algebraic_law"][0] for record in rows])
    centers = 2 * counts.reshape(2, -1) / SHOTS - 1
    bounds = [
        clopper_pearson(record["counts_from_algebraic_law"][0]) for record in rows
    ]
    extent = np.max(
        np.abs(2 * np.asarray(bounds).reshape(2, -1, 2) - 1 - centers[:, :, None]),
        axis=2,
    )
    error = []
    for center, rectangle in zip(centers.T, extent.T, strict=True):
        error.append(
            asin(hypot(*rectangle) / hypot(*center)) + native.ROUNDING_AMPLITUDE
        )
    assert 3 * max(error) < pi
    phase = atan2(centers[1, 0], centers[0, 0])
    assert 0 < phase - error[0] < phase + error[0] < pi / 2
    for xy in centers.T[1:]:
        current = atan2(xy[1], xy[0])
        phase = current + 2 * pi * round((2 * phase - current) / (2 * pi))
    absolute = error[-1] + holds[-1] * native.ROUNDING_AMPLITUDE
    return {
        "clock_unit": "native reference exchange",
        "local_holds": holds.tolist(),
        "quadratures_in_row_order": ["cosine", "sine"],
        "draws": rows,
        "parent_phase_interval": [
            (phase - absolute) / holds[-1],
            (phase + absolute) / holds[-1],
        ],
        "phase_alias_guards": {
            "maximum_rectangle_angle": max(error),
            "unwrap_multiplier": 2,
        },
    }


def clock_phase(source, rng):
    holds = 2 ** np.arange(11)
    phases = holds * source.parent_phase
    p = (1 + np.stack((np.cos(phases), np.sin(phases)))) / 2
    return recover_clock([draw((x, 1 - x), rng) for x in p.ravel()])


def reference_pulse_banks(rng, references):
    rows = {}
    for (dwell, contrast), mapping in references.items():
        records = {}
        for q, axes in mapping.items():
            records[str(q)] = {axis: draw(exits, rng) for axis, exits in axes.items()}
        rows[f"{dwell}:{contrast}"] = records
    return rows


def with_external_probe(law, reference):
    # Equal within-branch charge phase preserves the full detector law.
    joint = {}
    for (dwell, contrast), spectra in reference.items():
        for axis in ("X", "Y"):
            effect = np.array([spectra[q][axis] for q in native.CHARGES])
            joint[f"{dwell}:{contrast}:{axis}"] = (
                law[..., None] * effect[None, None, :, None, :]
            )
    return joint


def named_probe_axis():
    return f"{native.electric.DWELLS[0]}:8:X"


def probability_range(bank, index):
    raw = np.asarray(bank["computed_probability_centers"])
    counts = np.asarray(bank["counts_from_algebraic_law"])
    center = float(raw[index].sum())
    k = int(counts[index].sum())
    numerical = bank["signed_roundoff_and_probability_difference_l1"]
    lower, upper = clopper_pearson(k)
    return (
        [max(0.0, center - numerical), min(1.0, center + numerical)],
        [max(0.0, lower - numerical), min(1.0, upper + numerical)],
    )


def clock_vacuum_estimates(bank, parent, far, aperture, allowance):
    physical_count = (parent, far, ZERO_CHARGE, VACUUM, IN_PHASE_RETURN)
    entire_read = (parent, far, slice(None), slice(None), slice(None))
    hits = probability_range(bank, physical_count)
    mass = probability_range(bank, entire_read)
    result = {"model_accepted": hits[0], "simulated_count_interval": hits[1]}
    for stat, p, tot in zip(("computed", "draw"), hits, mass, strict=True):
        if aperture["positive_calibrated_phase_lines_below_threshold"]:
            result[stat] = native.no_light_bound(p, tot, aperture, allowance)
        else:
            pad = (
                sqrt(tot[1])
                * (
                    aperture["certified_off_light_one_mode_annihilator_bound"]
                    + aperture["zero_charge_opening_amplitude_allowance"]
                )
                + allowance
            )
            result[stat] = [0.0, 0.0]
            result[f"{stat}_outside_light_upper"] = min(1, pad**2)
    return result


def analyze_arms(tapes, aperture, far_reference):
    estimates = {}
    for name, panel in tapes.items():
        evidence = {}
        for read, (parent, far) in native.READS.items():
            rows = {}
            event = panel["banks"][read][named_probe_axis()]
            for i, p in enumerate(parent):
                for j, f in enumerate(far):
                    rows[f"{p}:{f}"] = clock_vacuum_estimates(
                        event,
                        i,
                        j,
                        aperture,
                        panel["physical_hilbert_amplitude_allowance"],
                    )
            evidence[read] = rows
        estimates[name] = evidence

    def lower_excess(read, location, kind):
        parent = estimates["excited_parent"][read][location][kind][0]
        background = max(
            estimates[arm][read][location][kind][1]
            for arm in ("cold_parent", "cut_restored_at_detector")
        )
        return parent - background

    highest = {}
    for kind in ("computed", "draw"):
        hot = estimates["excited_parent"]
        signs = [hot["both"][f"1:{f}"][kind] for f in (-1, 1)]
        omitted = hot["parent_only"]["1:None"][kind]
        high, low = signs
        if far_reference is None:
            reassigned = None
        else:
            w_range = far_reference[
                "model_far_high_probability_interval"
                if kind == "computed"
                else "simulated_far_high_probability_interval"
            ]
            reassigned = max(
                0,
                *(
                    (1 - w) * high[1] + w * low[1] - w * (1 - w) * omitted[0]
                    for w in w_range
                ),
            )
        highest[kind] = {
            "source_lower_joint_light_excess": lower_excess(
                "parent_only", "1:None", kind
            ),
            "no_parent_or_far_read_excess": lower_excess("neither", "None:None", kind),
            "higher_far_joint_excess": lower_excess("both", "1:-1", kind),
            "higher_far_after_mode_selection_bound": None
            if reassigned is None
            else high[0] - reassigned,
            "both_far_signs_after_mode_selection_bound": None
            if reassigned is None
            else high[0] + low[0] - 2 * reassigned,
            "induced_mode_probability_upper_per_far_sign": reassigned,
            "injected_bath_detector_positive": estimates["injected_bath_on_cut"][
                "parent_only"
            ]["1:None"][kind][0]
            > 0,
        }
    return {"all_read_intervals": estimates, "primary_comparisons": highest}


def source_standards(source, receiver, rng):
    g = source.guide
    if len(receiver.q_phases) == 1:
        mode = native.emitter.reflected(g.c, g.modes[:, 0].real)
        high = float((1 - mode[-2, -1]) / 2)
        result = draw((high, 1 - high), rng)
        k = result["counts_from_algebraic_law"][0]
        far_calibration = {
            "counts": result,
            "model_far_high_probability_interval": [
                max(0, high - native.ROUNDING_AMPLITUDE),
                min(1, high + native.ROUNDING_AMPLITUDE),
            ],
            "simulated_far_high_probability_interval": clopper_pearson(k),
        }
    else:
        far_calibration = None
    q = {}
    for sign, (_, report) in receiver.signed.items():
        p = report["on_line_acceptance"]
        q[str(sign)] = draw((p, 1 - p), rng)
    index = next(i for i, theta in enumerate(g.phi) if theta >= receiver.threshold)
    bright = native.emitter.reflected(g.c, g.modes[:, index].real)
    bright_bank = draw(receiver.observe(bright, 1.0, -1), rng)
    frame = g.r
    # The independent two-string ledger reads a neighboring handoff in the
    # actual pulse order. Removing the intervening link gives the zero cross
    # coefficient by physical factorization.
    midpoint = g.n // 2
    lower = 2 * midpoint
    motion = frame[lower + 2 : lower + 4, lower : lower + 2]
    handoff = float(np.max(np.abs(motion)))
    h = (1 + handoff) / 2
    return {
        "far_high_on_independently_prepared_light_mode": far_calibration,
        "signed_same_clock_acceptance_at_independently_enrolled_line": q,
        "bright_mode_clock_vacuum_and_signed_controls": bright_bank,
        "bright_mode_independent_index": index,
        "native_one_period_handoff": draw((h, 1 - h), rng),
        "severed_one_period_handoff": draw((0.5, 0.5), rng),
        "computed_handoff_contrast": handoff,
    }


def energy_allowance(source):
    guide = source.guide
    phase = guide.phi[0]
    unit = guide.modes[:, 0] / sqrt(2)
    target = np.exp(-1j * phase)
    modes = np.exp(1j * np.r_[guide.phi, -guide.phi[1:]])
    separation = float(np.min(abs(target - modes)))
    residual = float(np.linalg.norm(guide.r @ unit - target * unit))
    # The physical integral is a sum of local bounded contacts and waits.
    # Its quadratic orientation reduction has mean operator norm at most
    # two 100-unit terms per dimer and an additional endpoint pair.
    supported_perturbation = residual + 2e-13
    distance = supported_perturbation / (separation - 2 * supported_perturbation)
    amp_radius = 4 * (source.n + 1) * 200 * distance + 2e-10
    center = source.energy["ordinary_one_mode_minus_vacuum"]
    return {
        "center": center,
        "ordinary_energy_interval": [center - amp_radius, center + amp_radius],
        "mode_residual": residual,
        "separation_from_other_rotations": separation,
        "quadratic_comparison_allowance": amp_radius,
    }
