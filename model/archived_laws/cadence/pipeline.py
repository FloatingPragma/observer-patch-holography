"""End-to-end single-pipeline verification for the Cadence Law (v4, PURE 1-BIT BACKACTION, ZERO CHEATS).

Runs all nine core OPH conditions from ONE unified single-scale law
(h = gamma = 1/3, eta = 1/2 -> derived kappa = 1/6, local thermal init n_bar = 1 at omega_loc = sqrt(6)),
verifies shared causal-set consensus, non-classical Leggett-Garg & CHSH clicks, effective 2+1D QFT,
growing-ball holographic area law & First Law of Entanglement, and 3+1D de Sitter decoding strictly
across the air gap into `decoder.py`, archives 100% of all primary raw 1-bit clicks & traces under
`records/` with SHA-256 `records/MANIFEST.json`, writes `receipt.json`, and runs standalone
zero-simulator bit-for-bit disk replay via `replay.verify_all_tapes()`.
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
    # Clean any obsolete prior-version tapes so records/ holds strictly the current manifest files
    for old_f in RECORDS_DIR.glob("*.npz"):
        old_f.unlink()

    tape_l0 = RECORDS_DIR / "level0_finite_d2_d3.npz"
    tape_l2 = RECORDS_DIR / "level2_pure_1bit_480seam_tape.npz"
    tape_echo = RECORDS_DIR / "live_cooling_echoes_l2_l3.npz"

    print("[1/8] Auditing Move 1 & Move 2 carrier CPTP + Particle Paper thm:pair/thm:date + Move 1 area-openness bound...")
    carrier = premises.audit_carrier_and_pair_clocks()
    area_openness = premises.audit_move1_finite_record_bound()

    print("[2/8] Auditing OPH gauge forcing (12-port clicks, A_5/2I L1-L4, SU(3)xSU(2)xU(1), Z_6)...")
    gauge = premises.audit_gauge_forcing(levels=(1, 2, 3, 4))

    print("[3/8] Auditing sharp Lueders conditioning, CHSH 2*sqrt(2), Leggett-Garg K_3 > 1, and Premise A3 MaxEnt...")
    lueders_a3 = premises.audit_sharp_lueders_born_and_a3()
    lueders_a3["leggett_garg_corner_nonclassicality"] = premises.audit_leggett_garg_nonclassicality()

    print("[4/8] Running FULL 12-corner Level 0 finite-Hilbert-space sphere + d=24 Fock spectrum + 200-beat 1-bit stability + First Law...")
    finite_mem = premises.audit_full_level0_finite_memory_sphere(d3_trials=16, save_tape=tape_l0)
    finite_mem["exact_1bit_cptp_area_law_and_first_law_L2"] = premises.audit_area_law_and_first_law_of_entanglement()

    print("[5/8] Running Experiment A: settled spheres L1 & L2 + shared causal set consensus + discrete dS_3 caps L1-L3...")
    b_l1 = engine.run_settled_sphere_bundle(1, post_rounds=96, seed=2026)
    b_l2 = engine.run_settled_sphere_bundle(2, post_rounds=128, seed=2026)
    b_l3_caps = engine.run_discrete_cap_scaling_l3()

    print("[6/8] Running Experiment B: PURE 1-bit backaction on settled L2 (480 seams x 40 beats, 6,144 Phi/Pi, 2 observers, 100% archived)...")
    dyn_qft = engine.run_pure_1bit_settled_l2_bundle(
        b_l2["topo"],
        n_phi_trials=6144,
        n_pi_trials=6144,
        M_mon=40,
        save_tape=tape_l2,
    )

    print("[7/8] Running Experiment C: LIVE-COOLING echoes (L2 & L3) + single-history two-observer causal forecast...")
    echoes_l2_l3 = engine.run_live_cooling_echoes_bundle(
        b_l2["topo"], b_l3_caps["topo"], n_groups=64, save_tape=tape_echo
    )

    tape_files = [tape_l0, tape_l2, tape_echo]
    manifest = {
        "schema": "oph.cadence.records.manifest.v4",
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
        "schema": "oph.cadence.receipt.v4",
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
            "local_thermal_init_omega": "sqrt(6)",
            "pure_1bit_backaction_only": True,
        },
        "1_carrier_pair_clocks_and_area_openness": {
            **carrier,
            "proposition_finite_record_bound_move1": area_openness,
        },
        "2_oph_gauge_forcing": gauge,
        "3_sharp_lueders_born_and_a3": lueders_a3,
        "4_full_sphere_finite_memory_and_stability": finite_mem,
        "5_settled_sphere_and_radiation_L1": b_l1["summary"],
        "6_settled_sphere_and_radiation_L2": b_l2["summary"],
        "7_discrete_journal_ball_ds3_caps_L3": b_l3_caps["summary"],
        "8_pure_1bit_dynamical_qft_channels_and_lapse_L2": dyn_qft,
        "9_live_cooling_triggered_echoes_and_clocks_L2_L3": echoes_l2_l3,
        "archived_raw_tapes": manifest["files"],
    }
    out_path = HERE / "receipt.json"
    out_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")

    print("[8/8] Verifying standalone zero-simulator 100% disk replay against receipt.json...")
    rep = replay.verify_all_tapes(check_against_receipt=True)
    if not rep["all_verified"]:
        raise RuntimeError(f"Standalone disk replay failed: {rep['receipt_mismatches']}")
    print(f"Wrote {out_path} and verified 100% replay of all {len(tape_files)} archived raw tapes ({manifest['total_bytes']/1e6:.2f} MB) in {receipt['elapsed_seconds']}s")
    return receipt


if __name__ == "__main__":
    run_all()
