"""Can native operations select a same-sector zero of work on these four returns?"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from ..instrument import loaded_source, mass, source
from . import bench, storage

HERE = Path(__file__).resolve().parent


def run():
    ex, optical, _, _ = loaded_source()
    stationary_bytes = (
        HERE.parents[2] / "observer_metrology" / "conserved_charge" / "results.json"
    ).read_bytes()
    stationary = json.loads(stationary_bytes)
    fixed_points = []
    for archived_lab in stationary["labs"]:
        row = {}
        for p in mass.PORTS:
            data = archived_lab["ports"][p]["full"]
            if (
                data["rank_lower"] != 34
                or data["least_resolved"] <= data["spectral_error"]
            ):
                raise ValueError("full native-menu tomographic rank lost")
            row[str(p)] = {
                k: data[k] for k in ("rank_lower", "least_resolved", "spectral_error")
            }
        fixed_points.append(row)
    raw_results = []
    for seed in (375031, 375032):
        rng = np.random.default_rng(seed)
        lab = {}
        for port in mass.PORTS:
            word, raw, frame, _, _ = source(ex, port, optical["contrast"])
            stocks = bench.preparations(raw, frame)
            pulses = bench.gates(port, frame, optical["contrast"])
            # A single contact is used for the original homogeneous booking.
            q = sorted(bench.cell().neighbours[port])[0]
            first = bench.law.seam_kraus((port, q), np.sqrt(2))[1][3:, 3:]
            results = {}
            for arm, (rho, keep) in stocks.items():
                attempts = {
                    name: bench.tpm(rng, rho, frame, u, keep)
                    for name, u in pulses.items()
                }
                work = {name: bench.extracted(bins) for name, bins in attempts.items()}
                summary = {}
                for group in ("native", "external"):
                    domain = [v for k, v in work.items() if k.startswith(group + "/")]
                    summary[group] = {
                        "greatest_extraction_lower": max(v[1] for v in domain),
                        "greatest_extraction_upper": max(v[2] for v in domain),
                        "lowest_work_lower": min(v[1] for v in domain),
                        "lowest_work_upper": min(v[2] for v in domain),
                    }
                results[arm] = {
                    "native_contact_store_idle_then_fired_material_store_counts_then_refused": storage.native_storage(
                        rng, rho, frame, first, keep
                    ),
                    "unmeasured_source_to_external_store": {
                        str(n): storage.coherent_swap(
                            rng,
                            np.linalg.matrix_power(word, n)
                            @ rho
                            @ np.linalg.matrix_power(word, n).conj().T,
                            frame,
                            keep,
                        )
                        for n in ((0, 64) if arm == "unfiltered" else (0,))
                    },
                    "native_homogeneous_idle_plusminus_active_plusminus_refused": bench.homogeneous(
                        rng, rho, keep, first
                    ),
                    "tpm_initial_terminal_counts_then_refused": attempts,
                    "work_in_fixed_rungs": summary,
                }
            lab[str(port)] = results
        raw_results.append(lab)
    return {
        "schema": "mv.openwave.03.passive-reference.v1",
        "source": optical["cell_excerpt_sha256"],
        "native_menu_tomography_sha256": hashlib.sha256(stationary_bytes).hexdigest(),
        "native_menu_tomography": fixed_points,
        "seeds": [375031, 375032],
        "ports": list(mass.PORTS),
        "mesh": 64,
        "independent_battery_rung_in_chart_units": bench.RUNG,
        "meter_assignment": "Axial, positive and negative material labels assigned 0,+1,-1 battery rungs. This readout's angular energy scale is supplied, not fitted to the clock.",
        "shots": bench.SHOTS,
        "simultaneous_confidence": 0.99,
        "signed_interval_allowance": 32768,
        "labs": raw_results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choices = parser.add_mutually_exclusive_group(required=True)
    choices.add_argument("--check", action="store_true")
    choices.add_argument("--write", action="store_true")
    mode = parser.parse_args()
    path = HERE / "results.json"
    tape = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if mode.write:
        path.write_text(tape)
    elif path.read_text() != tape:
        raise SystemExit("changed passive reference comparison")
    else:
        print(
            "Reproduced both independent work registers and homogeneous self-bookings."
        )


if __name__ == "__main__":
    main()
