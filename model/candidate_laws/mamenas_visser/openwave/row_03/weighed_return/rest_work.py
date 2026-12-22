"""Rest-only energy audit on the unfiltered word and a finite creation-pointer comparison."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.electron_prediction.identity import (
    __main__ as identity,
)

from .instrument import (
    MESH,
    SHOTS,
    cartesian_probabilities,
    loaded_source,
    mass,
    rest,
    source,
)

HERE = Path(__file__).resolve().parent
OFFSETS = (0, 1, 2)
UNIT = 1.0
LOOKS = 4096
LOG = math.log(2 * LOOKS / 0.01)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def balanced_loader(weights, energies, debit):
    """Exact permutation of cartridge/material, mode and finite work-pointer slots.

    Ready stands for blank site and stocked cartridge, loaded for returned site
    and spent cartridge. Each mode has the same intrinsic energy in either place.
    Only the loaded site has the added unit-sector cost. Unavailable inputs hold.
    """
    dims = (2, 3, 5)
    addresses = np.arange(np.prod(dims)).reshape(dims)
    permutation = addresses.copy()
    for j in range(3):
        for k in range(debit, dims[2]):
            ready, loaded = (0, j, k), (1, j, k - debit)
            permutation[ready], permutation[loaded] = (
                addresses[loaded],
                addresses[ready],
            )
    operator = np.eye(addresses.size)[:, permutation.ravel()]
    levels = np.array(
        [
            1.0 + energies[j] + debit * UNIT * loaded + k * UNIT
            for loaded, j, k in np.ndindex(dims)
        ]
    )
    if not np.array_equal(operator.T @ operator, np.eye(addresses.size)):
        raise ArithmeticError("nonunitary return/creation coupling")
    energy_error = np.max(np.abs(levels - levels[permutation.ravel()]))
    if energy_error > 2e-14:
        raise ArithmeticError("an enabled or terminal slot violates conservation")
    initial = np.zeros(dims, dtype=complex)
    initial[0, :, 3] = weights
    out = (operator @ initial.ravel()).reshape(dims)
    pointer = np.sum(abs(out) ** 2, axis=(0, 1))
    final = out[1, :, 3 - debit]
    if np.max(abs(final - weights)) > 2e-14:
        raise ArithmeticError("loader disturbed a returned amplitude")
    return {
        "calibrated_work_units": debit * UNIT,
        "battery_before": [0, 0, 0, 1, 0],
        "battery_after": [round(v, 12) for v in pointer.tolist()],
        "reversible_slots": int(addresses.size),
        "max_balance_residual": float(energy_error),
        "unfiltered_material_fidelity": round(
            float(abs(np.vdot(weights, final)) ** 2), 12
        ),
    }


def native_replay(u, raw, sector, stops):
    """Compare all three outcome bins and both refusal bins for each original bank."""
    max_residual, max_change = 0.0, 0.0
    banks = 0
    for n, row in stops.items():
        leaf = np.linalg.matrix_power(u, int(n)) @ raw
        reference = cartesian_probabilities(np.outer(leaf, leaf.conj()))
        for delta in OFFSETS:
            shifted_word = np.exp(-1j * sector * delta * UNIT / MESH) * u
            shifted = np.linalg.matrix_power(shifted_word, int(n)) @ raw
            predictions = cartesian_probabilities(np.outer(shifted, shifted.conj()))
            for b, counts in row["cartesian"].items():
                if sum(counts) != SHOTS or counts[-2:] != [0, 0]:
                    raise ArithmeticError(
                        "native material denominator or sector mismatch"
                    )
                p = np.array([*predictions[b], 0.0, 0.0])
                max_residual = max(
                    max_residual, float(max(abs(np.asarray(counts) / SHOTS - p)))
                )
                max_change = max(
                    max_change,
                    float(max(abs(np.asarray(reference[b]) - predictions[b]))),
                )
        banks += len(row["cartesian"])
    radius = math.sqrt(LOG / (2 * SHOTS))
    if max_residual > radius or max_change > 2e-11:
        raise ArithmeticError("one of the original unfiltered terminal banks failed")
    return {
        "five_bin_banks": banks,
        "maximum_absolute_probability_change": max_change,
        "maximum_original_count_fraction_residual": max_residual,
        "probability_radius": radius,
    }


def modal_read(counts, rate):
    pos, axial, neg = counts
    total = pos + axial + neg
    signed = (pos - neg) / total
    radius = math.sqrt(2 * LOG / total)
    signed_bounds = [signed - radius, signed + radius]

    def scale(lo, hi):
        ends = [p * g for p in (lo, hi) for g in rate]
        return [min(ends), max(ends)]

    return {
        "counts_plus_axial_minus": counts,
        "signed_mean": signed,
        "signed_mean_interval": signed_bounds,
        "mean_above_axial_on_principal_word": scale(*signed_bounds),
        "mean_above_lowest_on_principal_word": scale(*(1 + x for x in signed_bounds)),
    }


def run():
    ex, optical, _, _ = loaded_source()
    native_raw = (HERE / "results.json").read_bytes()
    enrollment_raw = (identity.HERE / "results.json").read_bytes()
    native, enrolled = map(json.loads, (native_raw, enrollment_raw))
    if not (
        native["cell_sha256"]
        == enrolled["source_sha256"]
        == optical["cell_excerpt_sha256"]
    ):
        raise ValueError("rest-only readers have different level-13 preparations")
    if enrolled["slots"] != ["positive_circular", "axial_host", "negative_circular"]:
        raise ValueError("wrong enrollment ordering")
    sector_word = rest.sphere.first_word(ex)
    out, labs = {}, []
    for p in (*mass.PORTS, 7):
        u, raw, basis, _, fired = source(ex, p, optical["contrast"])
        weights = basis.conj().T @ raw
        eigenvalues = np.diag(basis.conj().T @ u @ basis)
        energies = -MESH * np.angle(eigenvalues)
        if not np.allclose(energies, [0, energies[1], -energies[1]], atol=4e-13):
            raise ArithmeticError("unrecognized principal material generator")
        if abs(abs(weights[1]) ** 2 - abs(weights[2]) ** 2) > 2e-13:
            raise ArithmeticError("raw real preparation lost circular conjugacy")
        out[str(p)] = {
            "sector": int(sector_word[p]),
            "principal_eigenenergies_axial_positive_negative": energies.tolist(),
            "source_modal_probabilities_axial_positive_negative": (
                abs(weights) ** 2
            ).tolist(),
            "offline_balanced_pointers": {
                str(d): balanced_loader(weights, energies, d) for d in OFFSETS
            }
            if sector_word[p]
            else {},
        }
        for k, lab in enumerate(native["labs"]):
            if len(labs) <= k:
                labs.append({})
            clock = lab["ports"][str(p)]["clock"]["raw"]
            row = {
                "native_terminal_replay": native_replay(
                    u, raw, sector_word[p], clock["stops"]
                )
            }
            if p in mass.PORTS:
                survey = [
                    s
                    for s in enrolled["labs"][k]["rows"]
                    if s["mesh"] == MESH and s["port"] == p
                ]
                if (
                    len(survey) != 1
                    or survey[0]["fired_word"] != fired
                    or survey[0]["contrast"] != optical["contrast"]
                ):
                    raise ValueError(
                        "modal population and terminal-clock sources differ"
                    )
                counts = survey[0]["enrollment_counts"]
                if sum(counts) != enrolled["shots_per_bank"]:
                    raise ValueError("missing unfiltered population starts")
                row["original_angular_clock_interval"] = clock[
                    "rate_per_radar_period_99"
                ]
                row["modal_read"] = modal_read(
                    counts, clock["rate_per_radar_period_99"]
                )
            labs[k][str(p)] = row
    return {
        "schema": "mv.openwave.03.rest-only-work.v1",
        "native_cartesian_counts_sha256": digest(native_raw),
        "modal_enrollment_counts_sha256": digest(enrollment_raw),
        "material_excerpt_sha256": native["cell_sha256"],
        "level_cell_mesh": [13, 0, MESH],
        "independent_modal_and_terminal_probability_simultaneous_confidence": 0.99,
        "cap_on_scalar_count_intervals": LOOKS,
        "angular_clock_interval_separate_confidence": 0.99,
        "battery_unit_per_radar_period_hbar": UNIT,
        "offline_control_only": "The energy-conserving source loader and its bulk-referenced offset are supplied control constructions. The native archive contains no creation battery.",
        "sources": out,
        "labs": labs,
    }


def main():
    args = argparse.ArgumentParser(description=__doc__)
    choice = args.add_mutually_exclusive_group(required=True)
    choice.add_argument("--write", action="store_true")
    choice.add_argument("--check", action="store_true")
    mode = args.parse_args()
    path = HERE / "rest-work.json"
    encoded = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if mode.write:
        path.write_text(encoded)
    elif encoded != path.read_text():
        raise SystemExit("Rest work comparison changed.")
    else:
        print(
            "Replayed original modal/Cartesian counts and balanced creation controls."
        )


if __name__ == "__main__":
    main()
