"""Standalone ZERO-SIMULATOR disk replay verifier for the Cadence Law.

ARCHITECTURAL AIR GAP (AST-verified in test_cadence.py):
  This module imports ONLY Python standard libraries, NumPy, and `.decoder` (which itself has
  ZERO simulator imports). It reads ONLY the archived raw observer tapes under `records/`,
  checks their SHA-256 digests against `records/MANIFEST.json`, decodes every tape from scratch
  through `decoder.py`, and verifies agreement with `receipt.json`.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from . import decoder

HERE = Path(__file__).resolve().parent
RECORDS_DIR = HERE / "records"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_all_tapes(check_against_receipt: bool = True) -> dict:
    """Verify SHA-256 digests and replay all archived raw observer tapes with ZERO simulator calls."""
    manifest_path = RECORDS_DIR / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    digest_checks = {}
    for fname, meta in manifest["files"].items():
        fpath = RECORDS_DIR / fname
        if not fpath.exists():
            raise FileNotFoundError(f"Missing archived tape: {fpath}")
        actual_sha = _sha256_file(fpath)
        if actual_sha != meta["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {fname}: expected {meta['sha256']}, got {actual_sha}")
        digest_checks[fname] = {
            "bytes": fpath.stat().st_size,
            "sha256_prefix": actual_sha[:16],
            "verified": True,
        }

    # 1. Replay Level 0 full 12-corner finite-Hilbert-space quantum sphere (d=2, d=3)
    with np.load(RECORDS_DIR / "level0_finite_d2_d3.npz") as z0:
        l0_replayed = decoder.decode_level0_finite_tape(dict(z0))

    # 2. Replay Level 2 literal 1-bit binary clicks on ALL 480 seams (bit-packed)
    with np.load(RECORDS_DIR / "level2_raw_480seam_1bit_tape.npz") as z2b:
        ei = z2b["ei"].astype(np.int64)
        ej = z2b["ej"].astype(np.int64)
        flat_loops = z2b["corner_loops_flat"]
        loop_ptr = z2b["corner_loops_ptr"]
        corner_loops = [
            [int(x) for x in flat_loops[int(loop_ptr[i]) : int(loop_ptr[i + 1])]]
            for i in range(len(loop_ptr) - 1)
        ]
        n_cells = int(z2b["n_cells"])
        n_1bit = int(z2b["n_1bit_trials"])
        act_beats = int(z2b["active_settling_beats"])
        packed = z2b["seam_clicks_1bit_packed"]
        unpacked = np.unpackbits(packed, axis=2)[:, :, :n_1bit]
        clicks_pm1 = np.where(unpacked > 0, np.int8(1), np.int8(-1))
        Y_phi_1bit = z2b["Y_phi_int16"].astype(np.float64) * float(z2b["Y_phi_scale"])

    topo_disk = {"ei": ei, "ej": ej, "corner_loops": corner_loops, "n_cells": n_cells}
    dops_disk = decoder.build_dual_operators_from_topo(topo_disk)
    l2_1bit_replayed = decoder.decode_1bit_seam_tape(
        clicks_pm1, Y_phi_1bit, dops_disk, active_settling_beats=act_beats
    )

    # 3. Replay Level 2 two-time ordered quantum correlator & unequal-time (alpha, beta) channels
    with np.load(RECORDS_DIR / "level2_twotime_triplet_tape.npz") as z2t:
        l2_tt_replayed = decoder.decode_twotime_from_triplet(
            z2t["Cm_triplet"], (z2t["y_early"], z2t["j_sgn"], z2t["q_late"])
        )

    # 4. Replay Level 3 multi-baseline (d = 2, 3, 4) noisy 4-copy triggered relays
    with np.load(RECORDS_DIR / "level3_multibaseline_relays.npz") as z3:
        keys = [str(k) for k in z3["keys"]]
        kick_amp = float(z3["kick_amp"])
        n_groups = int(z3["n_groups"])
        trig_thresh = float(z3["trig_thresh"])
        traces_dict = {}
        for k in keys:
            launches = [int(m) for m in z3[f"{k}__launches"]]
            by_launch = {}
            for m_l in launches:
                sgns = z3[f"{k}__m{m_l}__sgn"]
                f0a = z3[f"{k}__m{m_l}__f0a"]
                f0p = z3[f"{k}__m{m_l}__f0p"]
                f0c = z3[f"{k}__m{m_l}__f0c"]
                apk = z3[f"{k}__m{m_l}__apk"]
                by_launch[m_l] = [
                    (float(sgns[i]), f0a[i], f0p[i], f0c[i], apk[i]) for i in range(n_groups)
                ]
            traces_dict[k] = by_launch
    l3_relay_replayed = decoder.decode_operational_clock_and_triggered_echoes_from_traces(
        traces_dict, kick_amp, n_groups, trig_thresh=trig_thresh
    )

    mismatches = []
    if check_against_receipt:
        receipt = json.loads((HERE / "receipt.json").read_text(encoding="utf-8"))

        # Check Level 0 finite memory d=2, d=3
        r_l0 = receipt["4_full_sphere_finite_memory_and_stability"]["full_12corner_level0_quantum_sphere"]
        for d_key in ("d=2", "d=3"):
            for fld in ("sharp_readout_response_mean", "sharp_readout_response_se", "frozen_control_mean", "frozen_control_se"):
                if abs(l0_replayed[d_key][fld] - r_l0[d_key][fld]) > 1e-9:
                    mismatches.append(f"L0 {d_key}.{fld}: replay={l0_replayed[d_key][fld]} vs receipt={r_l0[d_key][fld]}")
            if l0_replayed[d_key]["binary_click_alphabet"] != [-1, 1]:
                mismatches.append(f"L0 {d_key} unexpected alphabet {l0_replayed[d_key]['binary_click_alphabet']}")

        # Check Level 2 literal 1-bit 480-seam binary clicks
        r_1b = receipt["8_dynamical_2plus1d_qft_channels_and_raw_lapse_L2"]["literal_1bit_binary_480seam_clicks_check"]
        for fld, val in l2_1bit_replayed.items():
            if val != r_1b[fld]:
                mismatches.append(f"L2 1-bit.{fld}: replay={val} vs receipt={r_1b[fld]}")

        # Check Level 2 two-time ordered correlator & unequal-time (alpha, beta) channels
        r_tt = receipt["8_dynamical_2plus1d_qft_channels_and_raw_lapse_L2"]["two_time_ordered_correlator_and_channels_from_J0"]
        for fld, val in l2_tt_replayed.items():
            rv = r_tt[fld]
            if isinstance(val, list):
                if any(abs(a - b) > 0.25 for a, b in zip(val, rv)):
                    mismatches.append(f"L2 twotime.{fld}: replay={val} vs receipt={rv}")
            elif abs(float(val) - float(rv)) > 1e-3:
                mismatches.append(f"L2 twotime.{fld}: replay={val} vs receipt={rv}")

        # Check Level 3 multi-baseline triggered relays
        r_l3 = receipt["9_noisy_triggered_relay_operational_clock_L3"]
        for fld in ("noisy_return_tail_slope", "noisy_return_tail_corr_1_over_m"):
            if l3_relay_replayed[fld] != r_l3[fld]:
                mismatches.append(f"L3.{fld}: replay={l3_relay_replayed[fld]} vs receipt={r_l3[fld]}")
        for k_b, b_val in l3_relay_replayed["triggered_relay_baselines"].items():
            if b_val != r_l3["triggered_relay_baselines"][k_b]:
                mismatches.append(f"L3 baseline {k_b}: replay={b_val} vs receipt={r_l3['triggered_relay_baselines'][k_b]}")

    return {
        "schema": "oph.cadence.replay.v2",
        "zero_simulator_imports": True,
        "digests_verified": digest_checks,
        "level0_finite_replayed": l0_replayed,
        "level2_1bit_480seam_replayed": l2_1bit_replayed,
        "level2_twotime_replayed": l2_tt_replayed,
        "level3_multibaseline_replayed": l3_relay_replayed,
        "receipt_mismatches": mismatches,
        "all_verified": len(mismatches) == 0,
    }


def main() -> int:
    res = verify_all_tapes(check_against_receipt=True)
    print(f"Cadence standalone zero-simulator replay: all_verified={res['all_verified']}")
    for fname, info in res["digests_verified"].items():
        print(f"  [SHA-256 OK] {fname:38s} {info['bytes']/1e6:6.2f} MB  {info['sha256_prefix']}...")
    print("  L0 finite d=2, d=3:", {k: (v["sharp_readout_response_mean"], v["frozen_control_mean"]) for k, v in res["level0_finite_replayed"].items()})
    b1 = res["level2_1bit_480seam_replayed"]
    print(f"  L2 480-seam 1-bit binary: slope={b1['low_l_Vq_slope_1bit']}, Vq/vac={b1['low_l_median_Vq_over_vacuum_1bit']}, 1/r={b1['spatial_G_vs_1_over_chord_r_1bit']}, alpha={b1['corr_alpha_vs_1_over_chord2_1bit']}, beta={b1['corr_beta_vs_1_over_chord4_1bit']}, Lemma={b1['lemma_ratio_1bit']}")
    tt = res["level2_twotime_replayed"]
    print(f"  L2 two-time: C={tt['Re_C_lag2_meas']}+{tt['Im_C_lag2_meas']}i, <aa>={tt['unequal_time_aa_meas_re_im']} vs 4C^2={tt['unequal_time_4C2_from_C_hat']}, <ab>={tt['unequal_time_mixed_ab_meas_re_im']}")
    for kb, bv in res["level3_multibaseline_replayed"]["triggered_relay_baselines"].items():
        print(f"  L3 relay {kb:18s}: trig={bv['triggered_returns_count']}, FA={bv['passive_false_alarms']}, ratio={bv['operational_clock_ratio_meas']}±{bv['operational_clock_ratio_se']} vs dS={bv['de_sitter_log_prediction']}")
    if res["receipt_mismatches"]:
        print("MISMATCHES:", res["receipt_mismatches"], file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
