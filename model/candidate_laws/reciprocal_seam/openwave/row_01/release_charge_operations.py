"""Resolve the booked terminal charge source and the joint charge readout of a strict pair."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ... import RELEASE
from ...coupled.electric_audit import operator_state_tables
from ...coupled.spin_test import NATIVE_TICKS, native_equal_ticks
from ...coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES, SPIN_SHAPE
from ...electric import CHARGE_THIRDS, swap_term
from ...experiments.neutral_current.native_preparation import TABLE_HASH
from ..receipts import matches


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
R7904 = LAW / "runs/level202-r7904"
COUNTS_HASH = "17135e41b16c4c1e487a5e20d908e338a5a8750f6c06f2a6ce6bf181f7325765"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def booking(incoming, parked, outgoing):
    """Resolve both exchanges at the same oriented gateway and keep the drive at the receiver."""
    send = swap_term(incoming, parked)
    home, receiver = send.left, send.right
    require((home, receiver) == (parked, incoming), "Outgoing booking lost its original stock")
    returned = swap_term(home, outgoing, send.flux)
    require((returned.left, returned.right) == (outgoing, parked), "Return did not restore the parked stock")
    source = CHARGE_THIRDS[outgoing] - CHARGE_THIRDS[receiver]
    home_change = CHARGE_THIRDS[returned.left] - CHARGE_THIRDS[incoming]
    receiver_change = CHARGE_THIRDS[returned.right] - CHARGE_THIRDS[parked]
    residuals = [returned.flux - home_change, -returned.flux - receiver_change]
    require(residuals == [0, -source], "Local Gauss residual is inconsistent with the driven current")
    return {"outward_after_first_swap": send.flux, "outward_after_return": returned.flux,
            "receiver_drive": source, "gauss_residual_changes_home_receiver": residuals}


def gross_currents():
    # The source grants a terminal turn only to a formed weak stock or a
    # single entangled with its held reference. All seven labels can be parked
    # in the algebraic swap test. Actual grants are counted separately.
    sectors = ((1, 2, 3), (4, 5))
    require(CHARGE_THIRDS == (0, 1, 1, 1, 0, -3, -3), "Unexpected calibrated stock charge")
    sources = Counter()
    for block in sectors:
        for incoming, outgoing in product(block, repeat=2):
            for parked in range(len(CHARGE_THIRDS)):
                entry = booking(incoming, parked, outgoing)
                sources[entry["receiver_drive"]] += 1
    require(set(sources) == {-3, 0, 3}, "Terminal branches give a fractional drive or omit a weak flip")
    return {"incoming_outgoing_parked_cases_by_drive_thirds": {str(k): v for k, v in sorted(sources.items())},
            "lower_to_upper_with_a_colour_parked": booking(5, 1, 4),
            "upper_to_lower_with_a_colour_parked": booking(4, 1, 5)}


def flip_probabilities(turns):
    """On a formed pair, equal Z readings require the active weak component to flip."""
    require(turns.ndim == 3 and turns.shape[1:] == (5, 5), "Expected one complete five-stock operator per word")
    require(not np.any(turns[:, :3, 3:]) and not np.any(turns[:, 3:, :3]),
            "A release word exchanges weak and colour stocks")
    require(np.max(np.abs(turns.conj().transpose(0, 2, 1) @ turns - np.eye(5))) < 5e-12,
            "Stock word fails normalization")
    probabilities = abs(turns[:, 3, 4])**2
    require(np.max(abs(probabilities - abs(turns[:, 4, 3])**2)) < 5e-12, "Unbalanced reverse weak flip")
    return probabilities


def compiled_menu():
    raw = gzip.decompress((LAW / "coupled/tables.bin.gz").read_bytes())
    require(sha256(raw).hexdigest() == TABLE_HASH, "Different compiled release table")
    correlation = np.frombuffer(raw, dtype="<f8", offset=NUMERIC_OFFSET + 8 * PROBABILITIES).reshape(SPIN_SHAPE)
    zz = correlation[:, :, 2, 2, :]
    charts, trials = operator_state_tables()
    require((len(charts), len(trials)) == zz.shape[:2], "Incomplete release menu")
    physical = np.empty_like(zz)
    for i, chart in enumerate(charts):
        raw_arm = trials @ chart
        physical[i, :, 0] = flip_probabilities(raw_arm)
        physical[i, :, 1] = flip_probabilities(chart.conj().T @ raw_arm)
    require(np.max(abs(physical - (1 + zz) / 2)) < 5e-12, "Charge-resolved amplitudes disagree with native Z/Z")

    # An analytic witness on the identity chart before reading any Z/Z table.
    # |<down|exp(-i theta P_w)|up>|^2 = sin^2(theta/2)(1-w_z^2).
    v = oriented_cell_frames()[1][:, 0]
    exact = sp.simplify(sp.sin(sp.pi / 12)**2 * (1 - v[2]**2 / v.dot(v)))
    contract = json.loads((LAW / "coupled/table-contract.json").read_bytes())
    ident = contract["chart_action_order"].index(list(range(12)))
    pulse = contract["trials"].index([[0, 1]])
    expected = (5 + sp.sqrt(5)) * (2 - sp.sqrt(3)) / 40
    require(sp.simplify(exact - expected) == 0 and np.all(abs(physical[ident, pulse] - float(exact)) < 5e-12),
            "Port-zero charged branch disagrees with the exact source frame")
    ticks = native_equal_ticks(zz)
    return {"table_sha256": TABLE_HASH, "signed_charts": len(charts), "trials_per_chart": len(trials),
            "arms": ["raw", "corrected"], "comparison_tolerance": 5e-12,
            "native_zz_arms_with_equal_sign_ballots": [int(n) for n in (ticks > 0).sum(axis=(0, 1))],
            "corrected_idle_charts_with_positive_roundoff_ballots": int(np.count_nonzero(ticks[:, 0, 1])),
            "maximum_equal_sign_ballots_on_corrected_idle": int(ticks[:, 0, 1].max()),
            "ballots_per_setting": NATIVE_TICKS,
            "port_zero_positive_on_identity_chart": {
                "chart": ident, "trial": pulse, "exact_flip_probability": "(5+sqrt(5))*(2-sqrt(3))/40",
                "native_equal_sign_ballots": [int(n) for n in ticks[ident, pulse]]}}


def original_pairs():
    """Read the released reporting-core Z/Z counts, with both arms on the same enrollment."""
    summary = json.loads((R7904 / "signed-detector-summary.json").read_bytes())
    manifest = json.loads((R7904 / "manifest.json").read_bytes())
    require(manifest["release"] == summary["release"] == RELEASE and manifest["run"] == R7904.name and
            summary["seed"] == manifest["seed"] and summary["reporting_owners"] == manifest["reporting_owners"] and
            summary["rows_sha256"] == manifest["files"][f"{R7904.name}/material/rows.u8"]["sha256"],
            "Detector counts do not name the native material preparation")
    path = R7904 / "signed-detector-counts.npz"
    require(sha256(path.read_bytes()).hexdigest() == summary["bin_sha256"] == COUNTS_HASH,
            "Different reporting-core detector counts")
    with np.load(path, allow_pickle=False) as archive:
        counts = archive["formed_idle"]
    require(counts.shape == (3, 3, 3) and counts.dtype.kind in "iu" and np.all(counts >= 0)
            and np.all(counts[:, :, 1:] <= counts[:, :, 0, None]), "Invalid original-pair counts")
    n, raw_opposite, corrected_opposite = map(int, counts[2, 2])
    require([n, raw_opposite, corrected_opposite] == summary["formed_idle_equal_axis"]["Z"],
            "Original-pair Z/Z counts disagree with the release")
    return {"run": manifest["run"], "release": RELEASE, "rows_sha256": summary["rows_sha256"],
            "counts_sha256": COUNTS_HASH, "enrolled_idle_zz_pairs": n,
            "raw_equal": n - raw_opposite, "corrected_equal": n - corrected_opposite}


def report():
    return {"current_budget_in_thirds": gross_currents(), "calibration": compiled_menu(),
            "released_formed_pairs": original_pairs()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "release-charge-operations.json", result), "Driven charge records differ")
    print(json.dumps(result, indent=2))
