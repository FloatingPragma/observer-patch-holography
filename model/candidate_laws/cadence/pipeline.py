"""End-to-end single-pipeline verification for the Cadence Law (ZERO CHEATS).

Runs all nine core OPH conditions from one law, verifies every settled-sphere claim strictly
across the air gap into `decoder.py`, and writes `receipt.json`.
"""
from __future__ import annotations

import json
from pathlib import Path
import time

from . import engine, law, premises

HERE = Path(__file__).resolve().parent


def run_all() -> dict:
    t0 = time.time()
    print("[1/7] Auditing Move 1 & Move 2 carrier CPTP + Particle Paper thm:pair/thm:date...")
    carrier = premises.audit_carrier_and_pair_clocks()

    print("[2/7] Auditing OPH gauge forcing (12-port clicks, A_5/2I L1-L4, SU(3)xSU(2)xU(1), Z_6)...")
    gauge = premises.audit_gauge_forcing(levels=(1, 2, 3, 4))

    print("[3/7] Auditing sharp Lueders conditioning, CHSH 2*sqrt(2), and Premise A3 MaxEnt...")
    lueders_a3 = premises.audit_sharp_lueders_born_and_a3()

    print("[4/7] Running FULL 12-corner Level 0 finite-Hilbert-space quantum sphere + 200-beat stability...")
    finite_mem = premises.audit_full_level0_finite_memory_sphere(d3_trials=16)

    print("[5/7] Running Experiment A: settled spheres L1 & L2 + discrete journal-ball dS_3 caps L1-L3...")
    b_l1 = engine.run_settled_sphere_bundle(1, post_rounds=96, seed=2026)
    b_l2 = engine.run_settled_sphere_bundle(2, post_rounds=128, seed=2026)
    b_l3_caps = engine.run_discrete_cap_scaling_l3()

    print("[6/7] Running Experiment B: settled L2 uncorrelated thermal start -> blind held-out 2+1D QFT, (alpha, beta), & raw CHM lapse...")
    dyn_qft = engine.run_dynamical_qft_and_channels_bundle(
        2, b_l2["topo"], b_l2["settled_E"], n_phi_trials=16000, n_pi_trials=6000, M_mon=36
    )

    print("[7/7] Running Experiment C: settled L3 noisy 4-copy triggered relays & operational de Sitter clock...")
    relay_l3 = engine.run_noisy_triggered_relay_bundle(b_l3_caps["topo"], n_groups=64)

    receipt = {
        "schema": "oph.cadence.receipt.v1",
        "law": law.NAME,
        "elapsed_seconds": round(time.time() - t0, 2),
        "constants": {
            "tie_sub_angle": "pi/24",
            "seam_electric_divisor": law.SEAM_ELECTRIC_DIVISOR,
            "dual_corner_step_h": "1/3",
            "cooling_ratio_eta": "1/2",
            "seam_flag_gamma": law.SEAM_FLAG_GAMMA,
            "seam_monitor_kappa": law.SEAM_MONITOR_KAPPA,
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
    }
    out_path = HERE / "receipt.json"
    out_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {receipt['elapsed_seconds']}s")
    return receipt


if __name__ == "__main__":
    run_all()
