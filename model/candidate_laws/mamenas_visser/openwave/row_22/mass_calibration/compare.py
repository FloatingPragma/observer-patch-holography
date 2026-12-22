"""Audit the physical mass scale against held work and archive records."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.nucleons.mass import (
    __main__ as nucleon,
)
from model.experiments.mamenas_visser_family_measurements.quarks.mass import (
    __main__ as quark,
)
from model.experiments.mamenas_visser_formation import dynamic_slice as sim

from ...observer_atlas.smart_batch.records import digest
from ..archive_colour_families import measure as archive


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "results.json"
QUARK_RECEIPT = quark.HERE / "results.json"
BRANCH_PHASES = [0.217, -0.431]


def nucleon_scales(receipt):
    table = receipt["primary_inputs_MeV"]
    proton, proton_uncertainty = table["proton_anchor_with_standard_uncertainty"]
    neutron, neutron_uncertainty = table["neutron_comparison_with_standard_uncertainty"]
    result = {}
    for i, lab in enumerate(receipt["labs"]):
        estimates = lab["workload"]["calibration"]
        for name, values in estimates.items():
            ratio = values["neutron_over_proton"]
            forward = (proton * np.array(ratio)).tolist()
            np.testing.assert_array_equal(forward, values["held_neutron_MeV"])
            inverse = [neutron / ratio[k] for k in (0, 2, 1)]
            if (
                not forward[1] > neutron + neutron_uncertainty
                or not inverse[2] < proton - proton_uncertainty
            ):
                raise ArithmeticError(
                    "Absolute-scale exclusion differs after reversing the anchor"
                )
            result.setdefault(name, []).append(
                {
                    "lab": i + 1,
                    "ratio_interval": ratio,
                    "proton_anchored_held_neutron_MeV": forward,
                    "proton_anchor_propagated_standard_uncertainty_MeV": proton_uncertainty
                    * ratio[0],
                    "neutron_anchored_held_proton_MeV": inverse,
                    "neutron_anchor_propagated_standard_uncertainty_MeV": neutron_uncertainty
                    / ratio[0],
                }
            )
    return {
        "physical_ratio": neutron / proton,
        "reference": table,
        "comparisons": result,
    }


def one_grid_line(record):
    decoded = quark.decode(record["bins"])
    if decoded != record["readout"] or len(decoded["joint_colour_lines"]) != 1:
        raise ValueError(
            "An old pair detector bank does not reproduce its unique grid line"
        )
    return decoded["joint_colour_lines"][0]


def quark_scales(receipt):
    all_reads = []
    for lab in receipt["labs"]:
        dials = quark.DIALS
        energies = np.array(
            [[one_grid_line(lab["additive"][a + b]) for b in dials] for a in dials]
        )
        all_splits = []
        for i, j in product(range(6), repeat=2):
            held = (np.arange(6)[:, None] != i) & (np.arange(6) != j)
            fit = energies[:, j, None] + energies[i, :] - energies[i, j]
            residual = fit[held] - energies[held]
            all_splits.append(
                {
                    "row_column_anchor": dials[i] + dials[j],
                    "held_count": int(held.sum()),
                    "max_grid_residual": int(abs(residual).max()),
                }
            )
        examples = []
        for fixed in (2, 3):
            probe = energies[:, 0] - energies[0, 0] + fixed
            conjugate = energies[0, :] - fixed
            np.testing.assert_array_equal(probe[:, None] + conjugate, energies)
            examples.append(
                {
                    "assumed_probe_A_in_meter_spacings": fixed,
                    "probe": probe.tolist(),
                    "conjugate": conjugate.tolist(),
                    "probe_C_over_A": float(probe[2] / probe[0]),
                }
            )
        native_readouts = [
            quark.decode(arm["bins"])
            for arm in lab["native_without_work_coupling"].values()
        ]
        if any(
            r["meter_lines"] or r["peak_tuning"] != 1 or r["spent_fraction"]
            for r in native_readouts
        ):
            raise ValueError(
                "The retained native work bank differs from the no-discharge control"
            )
        all_reads.append(
            {
                "clock_seed": lab["clock_seed"],
                "splits": all_splits,
                "grid_lines": energies.tolist(),
                "offset_examples": examples,
                "native_maximum_discharge_upper": max(
                    r["spent_interval"][1] for r in native_readouts
                ),
                "contact_control_line": one_grid_line(lab["contact_control"]),
                "opposite_offset_control_line": one_grid_line(
                    lab["opposite_offset_control"]
                ),
            }
        )
    design = quark.energy_design()
    kernel = np.array([1] * 6 + [-1] * 6)
    np.testing.assert_array_equal(design @ kernel, 0)
    return {
        "rank": int(np.linalg.matrix_rank(design)),
        "offset_kernel": kernel.tolist(),
        "labs": all_reads,
    }


def archive_invariance(owners):
    settings = set()
    records = 0
    for owner in owners:
        banks = np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype="u1").reshape(
            1000, 33
        )
        posts = [*law.LABELLING, *(pair for _, pair in owner["gateways"])]
        for edge, masks in zip(posts, banks.T, strict=True):
            settings.update((*edge, int(mask).bit_count()) for mask in np.unique(masks))
        records += banks.size
    errors = []
    for a, b, booking in sorted(settings):
        unitary = sim.rotation(a, b, booking)
        for projector, offset in zip(law.SECTORS, BRANCH_PHASES, strict=True):
            branch = unitary @ projector
            shifted = np.exp(1j * offset) * branch
            original = np.kron(branch.conj(), branch)
            comparison = np.kron(shifted.conj(), shifted)
            errors.append(float(np.max(np.abs(original - comparison))))
    if max(errors) > 1e-14:
        raise ArithmeticError(
            "A booked archive branch changes under the offset control"
        )
    return {
        "recorded_owner_booking_masks": records,
        "distinct_booked_settings": len(settings),
        "tested_sector_conditioned_branch_maps": len(errors),
        "branch_phase_offsets_radians": BRANCH_PHASES,
        "max_superoperator_entry_difference": max(errors),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    run = json.loads(archive.RUN.read_bytes())
    if digest(archive.RUN) != data["source"]["run_sha256"]:
        raise ValueError("Archive run identity differs")
    archive.verify_excerpt(data["excerpts"], run["archive"], data["source"])
    sources = {
        "quark_lab": QUARK_RECEIPT,
        "nucleon_lab": nucleon.RECEIPT,
        "slice_level_202": archive.RECEIPT,
    }
    result = {
        "source_sha256": {k: digest(v) for k, v in sources.items()},
        "nucleon_anchors": nucleon_scales(json.loads(nucleon.RECEIPT.read_bytes())),
        "quark_work_meter": quark_scales(json.loads(QUARK_RECEIPT.read_bytes())),
        "10m_archive_invariance": archive_invariance(data["excerpts"]),
    }
    encoded = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if args.record:
        with RECEIPT.open("x") as stream:
            stream.write(encoded)
    elif RECEIPT.read_text() != encoded:
        raise ValueError(
            "The mass calibration comparison does not reproduce its receipt"
        )
    print(json.dumps(result["10m_archive_invariance"], sort_keys=True))
    successes = sum(
        s["max_grid_residual"] == 0
        for lab in result["quark_work_meter"]["labs"]
        for s in lab["splits"]
    )
    print(
        f"Quark work grid has {successes} exact held fits over both labs and all row-column anchors."
    )


if __name__ == "__main__":
    main()
