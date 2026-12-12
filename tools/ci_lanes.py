#!/usr/bin/env python3
"""Lane table for the nightly certificate replays (nightly.yml).

Each lane is one independent replay: shell commands run from the repository
root with the lane's environment. A lane belongs to one install profile (root
or model dependency pins). The runner packs the lanes of one profile into a
fixed number of buckets by their measured minutes, so a workflow matrix job
only names its bucket:

    python tools/ci_lanes.py run --profile root --bucket 0 --buckets 6
    python tools/ci_lanes.py run --lane m1_quantum_transport
    python tools/ci_lanes.py run --lane matched_einstein_limit  # all Einstein suites
    python tools/ci_lanes.py list --profile model --buckets 6

Every lane in a bucket runs even after an earlier one fails; the bucket exits
non-zero when any lane failed and prints a summary with durations.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

BLAS1 = {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
CODE = {"PYTHONPATH": "code"}


@dataclass(frozen=True)
class Lane:
    name: str
    profile: str
    minutes: float
    commands: tuple[str, ...]
    env: dict[str, str] = field(default_factory=dict)


def lane(name, profile, minutes, *commands, env=None):
    return Lane(name, profile, minutes, tuple(commands), dict(env or {}))


def pytest_lane(name, minutes, path, *, profile="root", env=None, flags="-q"):
    return lane(name, profile, minutes, f"python -m pytest {flags} {path}", env=env)


def einstein_lanes() -> list[Lane]:
    """Partition pytest paths, retaining discovery in each parent directory.

    Expensive regional station measurements run independently of the other
    modular certificates. Every nested file or package has one owner.
    """
    root = Path("code/matched_einstein_limit")
    source = root / "source_implication"
    regional = source / "directional_stress" / "regional_modular"
    # Approximate single-threaded linux/amd64 replay minutes for local packing.
    # Hosted CI schedules each suite as an independent job.
    suites = {
        "regional_modular": (10, [regional]),
        "regional_stations": (8, [regional / "test_station_region.py",
                                   regional / "test_occupation_clock.py",
                                   regional / "station_memories"]),
        "full_algebra": (13, [source / "full_algebra"]),
        "optical": (11, [source / "common_front", source / "jacobi_screen", source / "shared_radar",
                         root / "rate_geometry" / "seam_strain" / "weak_ruler"]),
        "regional_response": (15, [source / "directional_stress", source / "full_geometry",
                                   source / "material_clocks", source / "dressed_charge"]),
        "remaining": (10, [root]),
    }
    all_paths = [path for _, paths in suites.values() for path in paths]
    lanes = []
    for name, (minutes, paths) in suites.items():
        # Ignore only the next level of separately owned suites. Pytest
        # discovers every test in the remaining hierarchy in the ordinary way.
        nested = [p for p in all_paths if any(q in p.parents for q in paths)]
        exclusions = [p for p in nested if not any(q in p.parents for q in nested)]
        targets = [p.as_posix() for p in paths] + [f"--ignore={p.as_posix()}" for p in exclusions]
        lanes.append(pytest_lane(f"einstein_{name}", minutes, " ".join(targets),
                                 profile="model", flags="-q -W error", env={**CODE, **BLAS1}))
    return lanes


LANES: tuple[Lane, ...] = (
    # ------------------------------------------------------------------
    # Root requirements: code/ replays and their controls.
    lane("causal_poset_archive", "root", 2,
         "python evidence/source_net_causal_poset/verify_causal_poset_archive.py", env=BLAS1),
    pytest_lane("collar_gap", 1, "code/yang_mills/test_collar_gap_certificate.py "
                "code/yang_mills/tests/test_finite_collar_gap_certificate.py "
                "code/yang_mills/tests/test_collar_certificate_accounting.py tools/test_strict_json.py",
                flags="-q -W error"),
    lane("consensus", "root", 1.5, "python -W error -m pytest -q code/consensus", env=BLAS1),
    lane("cosmology_accounting", "root", 0.5,
         "python -m pytest -q code/cosmology/fixed_capacity_wlaw code/cosmology/postdiction_ledger -W error",
         "python code/cosmology/postdiction_ledger/verify_cosmology_postdiction_ledger_independent.py",
         "python -m pytest -q -W error code/cosmology/rar_deep_regime/double_ring_pressure "
         "code/cosmology/rar_deep_regime/brightness_pairs", env={**CODE, **BLAS1}),
    lane("finite_gauge_transfer", "root", 2,
         "python -W error -m pytest -q code/yang_mills/tests/test_z2_finite_transfer_receipt.py "
         "code/yang_mills/tests/test_z2_finite_transfer_verifier.py code/yang_mills/tests/test_z2_transfer_spectrum.py "
         "code/yang_mills/tests/test_z2_kogut_precision.py code/yang_mills/tests/test_z2_full_space_controls.py "
         "code/yang_mills/tests/test_kogut_susskind_fiber_rate_instances.py code/yang_mills/tests/test_su2_cubic_gap.py "
         "code/yang_mills/tests/test_loop_vacuum_controls.py",
         "python -W error -m pytest -q code/edge_sectors tools/test_post_r2029_audit_surfaces.py", env=BLAS1),
    pytest_lane("geometry", 2, "code/geometry", env={"OPENBLAS_NUM_THREADS": "1"}),
    lane("k7_gauge_kinetic_cross", "root", 1,
         "python code/angular_sprint/k7_gauge_kinetic_cross_control.py --check",
         "python code/angular_sprint/verify_k7_gauge_kinetic_cross_control_independent.py "
         "--receipt code/angular_sprint/runtime/k7_gauge_kinetic_cross_control.json",
         "python code/angular_sprint/kinetic_form_selection_certificate.py --verify",
         "python code/angular_sprint/verify_kinetic_form_selection_independent.py "
         "--receipt code/angular_sprint/runtime/kinetic_form_selection_receipt.json"),
    pytest_lane("level202_screen", 0.5, "code/cosmology/level202_screen -W error", env={"OPENBLAS_NUM_THREADS": "1"}),
    pytest_lane("m1_interfaces", 1, "code/m1_interfaces"),
    pytest_lane("m1_necessity", 1.5, "code/m1_necessity"),
    pytest_lane("m1_operational_clocks", 1, "code/m1_operational_clocks"),
    pytest_lane("m1_quantum_transport", 2.5, "code/m1_quantum_transport"),
    pytest_lane("m1_source_realization", 1.5, "code/m1_source_realization"),
    pytest_lane("m1_vacuum_fidelity", 1, "code/m1_vacuum_fidelity", flags="-q -W error"),
    lane("mckay_golden_field", "root", 1.5,
         'python -B code/a5_closure/mckay_golden_field_certificate.py --output "$LANE_TMP/mckay-golden-raw.json"',
         'python -B code/a5_closure/verify_mckay_golden_field_independent.py --input "$LANE_TMP/mckay-golden-raw.json" '
         '--output "$LANE_TMP/mckay-golden-verified.json"',
         "python -B code/a5_closure/test_mckay_golden_field_certificate.py",
         "python -B code/a5_closure/test_mckay_golden_field_cross_control.py",
         "python -B code/a5_closure/verify_mckay_golden_field_cross_control.py"),
    lane("neutral_packet", "root", 2,
         "python -m pytest -q -W error code/electromagnetism/test_neutral_packet_projection.py "
         "code/electromagnetism/test_neutral_packet_observables.py code/electromagnetism/test_whitney_quantum_packet.py",
         "python -m pytest -q -W error code/electromagnetism/test_whitney_interacting_quantum.py",
         env={"OPENBLAS_NUM_THREADS": "1"}),
    lane("private_links", "root", 0.5, "python tools/check_private_links.py"),
    pytest_lane("quantum_information", 2.5,
                "code/quantum_information code/collar_alignment code/maxent",
                env={**CODE, "OPENBLAS_NUM_THREADS": "1"}),
    lane("radial_inverse", "root", 1,
         "python -W error -m pytest -q code/cosmology/test_oph_radial_lift_330.py", env=BLAS1),
    pytest_lane("rg_principle", 1, "code/rg_principle"),
    lane("ringdown_arithmetic", "root", 1, "python -W error -m pytest -q code/gravitation/ringdown_comb"),
    lane("source_selection_model", "root", 6.5,
         "python -m source_selection_model.verify", "python -m source_record_gluing.verify",
         "python -m pytest -q code/source_selection_model code/source_record_gluing", env=CODE),
    lane("qft_wz_oracle", "root", 0.5,
         "cd code/particles/calibration/q1_q4_wz_theorem_oracle && python verify_symbolic_q1_q4_wz.py "
         "&& python -m unittest test_theorem_oracle.py"),
    pytest_lane("additional_evidence", 1, "code/P_derivation/test_selection_accounting.py "
                "code/P_derivation/test_printed_pair_identity.py "
                "evidence/source_net_causal_poset/manifold_refinement/test_verify.py "
                "code/thermodynamics/test_collar_stationary_regressions.py "
                "code/thermodynamics/test_exact_count_chain_controls.py tools/test_check_docs_policy.py "
                "code/a5_closure/tests/test_galois_port_frame_certificate.py "
                "code/a5_closure/tests/test_port_gram_support_attachment.py"),
    # The package vendors its own oph_exact and needs its root on the path.
    pytest_lane("sampled_manifold", 0.5,
                "evidence/source_net_causal_poset/manifold_sampled/tests/test_exact_source_net_manifold_sampled.py "
                "evidence/source_net_causal_poset/manifold_sampled/tests/test_retained_receipt_mutations.py",
                env={"PYTHONPATH": "evidence/source_net_causal_poset/manifold_sampled"}),
    lane("certificate_smoke", "root", 3,
         "python tools/run_mandatory_suite.py --certificate-smoke-only",
         "python -m pytest -q code/a5_closure/tests/test_source_repair_generator_certificate.py"),

    # ------------------------------------------------------------------
    *einstein_lanes(),

    # Model requirements (model/requirements.txt): programs of the
    # candidate laws and the theory certificates that use the same pins.
    lane("candidate_laws", "model", 4,
         "python -B -O -m model carrier",
         "python -B -O -W error -m model.candidate_laws.frame_transport.flux_audit",
         "python -B -m model --full",
         "python -B -m model run --law interval_echo --full",
         "python -B -O -m model run --law contrast_memory_spherical_v1",
         "python -B -W error -m model run --law interval_echo_partition_repair --full",
         "python -B -W error -m model run --law interval_echo_published_records --check",
         "python -B -O -m model run --law scalar_channel",
         "python -B -O -m model run --law scalar_channel --extended",
         "python -B -O -W error -m model.candidate_laws.frame_transport.gateway_channel",
         "python -B -O -W error -m model run --law private_record_walk --check",
         "python -B -O -m model evaluate --check",
         env={**BLAS1, "PYTHONDONTWRITEBYTECODE": "1"}),
    lane("model_experiments", "model", 6,
         "python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_01.spatial_charge_source",
         "python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_01.crossing_charge.probe --verify",
         "python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_01.crossing_charge.second_moment --verify",
         "python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_01.crossing_charge.stored_counts",
         "python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.balance_laws --verify",
         "python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.pair_interaction --verify",
         "python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.stock_flight --verify",
         "python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_03.release_clock --verify",
         "python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_26.closed_surfaces --verify",
         "python -B -O -W error -m model.candidate_laws.frame_transport.probe_replay",
         "python -B -O -W error -m model.candidate_laws.frame_transport.gateway_interference",
         "python -B -O -W error -m model.experiments.interval_echo_encounter.gateway",
         "python -B -O -W error -m model.experiments.interval_echo_encounter.gateway_complement",
         "python -B -O -W error -m model.experiments.interval_echo_encounter.gateway_message",
         "python -B -O -W error -m model.experiments.cage",
         "python -B -O -W error -m model.experiments.contact.material_radar",
         "python -B -O -W error -m model.experiments.contact.radar_checks",
         "python -B -O -W error -m model.experiments.contact.message_replay",
         "python -B -O -W error -m model.experiments.interval_echo_encounter.dwell",
         "python -B -O -W error -m model.experiments.interval_echo_encounter.dwell_scaling",
         "python -B -O -W error -m model.experiments.interval_echo_encounter.dwell_checks",
         "python -B -O -W error -m model.experiments.seam_program",
         "python -B -O -W error -m model.experiments.seam_program.preparation",
         "python -B -O -W error -m model.experiments.seam_program.receiver",
         "python -B -O -W error -m model.experiments.seam_program.clocked_run",
         "python -B -O -W error -m model.experiments.seam_program.free_marker",
         "python -B -O -W error -m model.experiments.interval_echo_space.shells",
         "python -B -O -W error -m model.experiments.interval_echo_space.shell_spectroscopy",
         "python -B -O -W error -m model.experiments.interval_echo_space.shell_beats",
         "python -B -O -W error -m model.experiments.interval_echo_encounter.return_lines",
         "python -B -O -m model.experiments.contrast_clock",
         "python -B -O -W error -m model.benchmarks.eight_slot_torus.formed_clocks.fringe",
         "python -B -O -W error -m model.benchmarks.eight_slot_torus.formed_clocks.fringe_resonance",
         "python -B -O -W error -m model.benchmarks.eight_slot_torus.formed_clocks.fringe_flight",
         "python -B -O -W error -m model.benchmarks.eight_slot_torus.formed_clocks.fringe_reference",
         env={**BLAS1, "PYTHONDONTWRITEBYTECODE": "1"}),
    lane("support_refinement", "model", 2,
         "python -m pytest -q -W error code/support_refinement",
         "python -m support_refinement --check code/support_refinement/results.json", env={**CODE, **BLAS1}),
    lane("defect_particle_classes", "model", 1,
         "python -m defect_particle_classes --check",
         "python -m pytest -q -W error code/defect_particle_classes", env={**CODE, **BLAS1}),
    lane("maxwell_certificates", "model", 1,
         "python -m pytest -q -W error code/maxwell_local_selection code/maxwell_weak_field", env={**CODE, **BLAS1}),
    lane("selection_certificates", "model", 1,
         "python -m pytest -q -W error code/carrier_selection_reduction code/finite_instrument_calibration",
         env={**CODE, **BLAS1}),
    lane("reciprocal_seam_v3_transport", "model", 0.5,
         "python -OB -W error -m model.candidate_laws.reciprocal_seam.transport.replay --full --check", env=BLAS1),
    lane("screen_coherence", "model", 0.5,
         "python -m pytest -q -W error code/cosmology/screen_coherence", env=BLAS1),
)


def select(profile: str | None) -> list[Lane]:
    return [x for x in LANES if profile is None or x.profile == profile]


def pack(lanes: list[Lane], buckets: int) -> list[list[Lane]]:
    """Longest-processing-time packing; deterministic for a fixed lane table."""
    if buckets < 1:
        raise SystemExit("--buckets must be positive")
    bins: list[list[Lane]] = [[] for _ in range(buckets)]
    loads = [0.0] * buckets
    for item in sorted(lanes, key=lambda x: (-x.minutes, x.name)):
        index = min(range(buckets), key=lambda i: (loads[i], i))
        bins[index].append(item)
        loads[index] += item.minutes
    return bins


def run_lane(item: Lane, tmp_root: Path) -> tuple[bool, float]:
    tmp = tmp_root / item.name
    tmp.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env.update(item.env)
    env["LANE_TMP"] = str(tmp)
    start = time.monotonic()
    ok = True
    print(f"::group::lane {item.name}", flush=True)
    for command in item.commands:
        print(f"$ {command}", flush=True)
        result = subprocess.run(["bash", "-c", "set -euo pipefail\n" + command], cwd=ROOT, env=env)
        if result.returncode != 0:
            print(f"::error::lane {item.name} failed (exit {result.returncode}): {command}", flush=True)
            ok = False
            break
    print("::endgroup::", flush=True)
    return ok, time.monotonic() - start


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("action", choices=("run", "list"))
    parser.add_argument("--profile", choices=("root", "model"))
    parser.add_argument("--bucket", type=int)
    parser.add_argument("--buckets", type=int, default=1)
    parser.add_argument("--lane", action="append", default=[])
    args = parser.parse_args()

    names = [x.name for x in LANES]
    duplicates = sorted({n for n in names if names.count(n) > 1})
    if duplicates:
        raise SystemExit("duplicate lane names: " + ", ".join(duplicates))

    if args.lane:
        # Preserve the original single-lane CLI for local full-suite replays.
        selected = []
        for name in args.lane:
            if name == "matched_einstein_limit":
                selected.extend(x.name for x in LANES if x.name.startswith("einstein_"))
            else:
                selected.append(name)
        by_name = {x.name: x for x in LANES}
        unknown = [n for n in selected if n not in by_name]
        if unknown:
            raise SystemExit("unknown lanes: " + ", ".join(unknown))
        groups = [[by_name[n] for n in selected]]
    else:
        lanes = select(args.profile)
        if not lanes:
            raise SystemExit("no lanes match the selection")
        groups = pack(lanes, args.buckets)
        if args.bucket is not None:
            if not 0 <= args.bucket < args.buckets:
                raise SystemExit("--bucket must satisfy 0 <= bucket < --buckets")
            groups = [groups[args.bucket]]

    if args.action == "list":
        for index, group in enumerate(groups):
            load = sum(x.minutes for x in group)
            print(f"bucket {index}: {load:.1f} min: " + ", ".join(x.name for x in group))
        return

    tmp_root = Path(os.environ.get("RUNNER_TEMP") or ROOT / "temp") / "ci-lanes"
    results = []
    for group in groups:
        for item in group:
            ok, seconds = run_lane(item, tmp_root)
            results.append((item.name, ok, seconds))
    print("\nlane summary:")
    for name, ok, seconds in results:
        print(f"  {'PASS' if ok else 'FAIL'} {seconds:7.1f}s {name}")
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        raise SystemExit("failed lanes: " + ", ".join(failed))


if __name__ == "__main__":
    main()
