"""End-to-end single-pipeline verification for the Cadence Law (v2, ZERO CHEATS).

Runs all nine core OPH conditions from ONE unified 3-rational-constant law
(h = 1/3, gamma = 1/3, eta = 1/2 -> kappa = 1/6), verifies every settled-sphere claim strictly
across the air gap into `decoder.py`, archives raw undecoded observer tapes under `records/`
with SHA-256 `records/MANIFEST.json`, writes `receipt.json`, and runs standalone zero-simulator
disk replay via `replay.verify_all_tapes()`.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import time

from . import engine, law, premises, replay

HERE = Path(__file__).resolve().parent
RECORDS_DIR = HERE / "records"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_all() -> dict:
    t0 = time.time()
    RECORDS_DIR.mkdir(parents=True, exist_ok=True)
    tape_l0 = RECORDS_DIR / "level0_finite_d2_d3.npz"
    tape_l2_1bit = RECORDS_DIR / "level2_raw_480seam_1bit_tape.npz"
    tape_l2_tt = RECORDS_DIR / "level2_twotime_triplet_tape.npz"
    tape_l3 = RECORDS_DIR / "level3_multibaseline_relays.npz"

    print("[1/8] Auditing Move 1 & Move 2 carrier CPTP + Particle Paper thm:pair/thm:date...")
    carrier = premises.audit_carrier_and_pair_clocks()

    print("[2/8] Auditing OPH gauge forcing (12-port clicks, A_5/2I L1-L4, SU(3)xSU(2)xU(1), Z_6)...")
    gauge = premises.audit_gauge_forcing(levels=(1, 2, 3, 4))

    print("[3/8] Auditing sharp Lueders conditioning, CHSH 2*sqrt(2), and Premise A3 MaxEnt...")
    lueders_a3 = premises.audit_sharp_lueders_born_and_a3()

    print("[4/8] Running FULL 12-corner Level 0 finite-Hilbert-space sphere + certified transfer bound + 200-beat stability...")
    finite_mem = premises.audit_full_level0_finite_memory_sphere(d3_trials=16, save_tape=tape_l0)

    print("[5/8] Running Experiment A: settled spheres L1 & L2 + discrete journal-ball dS_3 caps L1-L3...")
    b_l1 = engine.run_settled_sphere_bundle(1, post_rounds=96, seed=2026)
    b_l2 = engine.run_settled_sphere_bundle(2, post_rounds=128, seed=2026)
    b_l3_caps = engine.run_discrete_cap_scaling_l3()

    print("[6/8] Running Experiment B: interleaved Move 1 + Move 2 cooling on L2 (480-seam 4-bit + literal 1-bit clicks)...")
    dyn_qft = engine.run_dynamical_qft_and_channels_bundle(
        2,
        b_l2["topo"],
        b_l2["settled_E"],
        n_phi_trials=16000,
        n_pi_trials=10000,
        M_mon=36,
        n_1bit_trials=2048,
        save_1bit_tape=tape_l2_1bit,
        save_twotime_tape=tape_l2_tt,
    )

    print("[7/8] Running Experiment C: settled L3 exact cooled covariance -> multi-baseline d=2,3,4 triggered relays...")
    relay_l3 = engine.run_noisy_triggered_relay_bundle(b_l3_caps["topo"], n_groups=64, save_tape=tape_l3)

    # Write SHA-256 manifest of all archived raw observer tapes
    tape_files = [tape_l0, tape_l2_1bit, tape_l2_tt, tape_l3]
    manifest = {
        "schema": "oph.cadence.records.manifest.v2",
        "law": law.NAME,
        "files": {
            p.name: {
                "bytes": p.stat().st_size,
                "sha256": _sha256_file(p),
            }
            for p in tape_files
        },
        "total_bytes": sum(p.stat().st_size for p in tape_files),
    }
    (RECORDS_DIR / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    receipt = {
        "schema": "oph.cadence.receipt.v2",
        "law": law.NAME,
        "elapsed_seconds": round(time.time() - t0, 2),
        "constants": {
            "tie_sub_angle": "pi/24",
            "seam_electric_divisor": law.SEAM_ELECTRIC_DIVISOR,
            "charge_thirds_unit": 3,
            "dual_corner_step_h": "1/3",
            "seam_flag_gamma": "1/3",
            "cooling_ratio_eta": "1/2",
            "derived_seam_monitor_kappa": "gamma^2/(2h) = 1/6",
        },
        "1_carrier_and_pair_clocks": carrier,
        "2_oph_gauge_forcing": gauge,
        "3_sharp_lueders_born_and_a3": lueders_a3,
        "4_full_sphere_finite_memory_and_stability": finite_mem,
        "5_settled_sphere_and_radiation_L1": b_l1["summary"],
        "6_settled_sphere_and_radiation_L2": b_l2["summary"],
        "7_discrete_journal_ball_ds3_caps_L3": b_l3_caps["summary"],
        "8_dynamical_2plus1d_qft_channels_and_raw_lapse_L2": dyn_qft,
        "9_noisy_triggered_relay_operational_clock_L3": relay_l3,
        "archived_raw_tapes": manifest["files"],
    }
    out_path = HERE / "receipt.json"
    out_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")

    print("[8/8] Verifying standalone zero-simulator disk replay against receipt.json...")
    rep = replay.verify_all_tapes(check_against_receipt=True)
    if not rep["all_verified"]:
        raise RuntimeError(f"Standalone disk replay failed: {rep['receipt_mismatches']}")
    print(f"Wrote {out_path} and verified all {len(tape_files)} archived raw tapes ({manifest['total_bytes']/1e6:.2f} MB) in {receipt['elapsed_seconds']}s")
    return receipt


if __name__ == "__main__":
    run_all()
