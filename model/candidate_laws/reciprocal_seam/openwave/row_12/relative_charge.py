"""Read colour-to-weak electric charge ratios from signed, chart-corrected return counts."""

import argparse
from hashlib import file_digest
import json
import math
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
# The registered weights use the count reader from the material-release archive.
sys.path[:0] = [str(LAW / "experiments/neutral_current"),
                str(LAW.parent / "reciprocal_seam_history/experiments/neutral_current")]
from q_projection import native_weights

# Two carriers and the quiet-contour subset of the Level 202 carrier. For each,
# cover one positive weak calibration and three true ratios simultaneously.
FAMILY = 12
ALLOWANCE = math.log(2 * FAMILY / .05) / 2


def check_file(path, digest):
    with path.open("rb") as f:
        if file_digest(f, "sha256").hexdigest() != digest:
            raise ValueError(f"Input digest differs for {path.name}")


def read13(folder):
    identity = json.loads((LAW.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json").read_text())
    if not identity["passed"] or identity["owners_compared_exhaustively"] != 20 * 4**13:
        raise ValueError("Incomplete Level 13 material identification")
    check_file(folder / "manifest.json", identity["archived_manifest_sha256"])
    metadata = json.loads((folder / "manifest.json").read_text())["provenance"]["metadata_sha256"]
    for name in ("tables.json", "detector-counts.npz"):
        check_file(folder / name, metadata[name])
    contract = json.loads((folder / "tables.json").read_text())
    if contract["analyzers"][:4] != ["00-11", "11-22", "22-33", "33-44"]:
        raise ValueError("Unexpected diagonal comparison")
    # Pulses are indexed at the destination. Decode the measured chart to group
    # them by the corresponding outgoing source-frame port.
    lookup = {tuple(map(tuple, word)): i for i, word in enumerate(contract["trials"])}
    native = np.array([[[lookup[((p, s),)] for s in (1, -1)] for p in frame]
                       for frame in contract["chart_action_order"]])
    charts = np.arange(len(native))[:, None, None]
    with np.load(folder / "detector-counts.npz", allow_pickle=False) as f:
        counts = [f[key][charts, native, :4].sum(axis=0, dtype=np.int64)
                  for key in ("unformed_n", "unformed_return_plus")]
    return counts, contract, {k: metadata[k] for k in ("tables.json", "detector-counts.npz")}


def quiet_faces(owners, neighbors, reverse, rows, core):
    """Enclose a station by its three faces and read both ends of every seam."""
    quiet = np.ones(len(owners), dtype=bool)
    complete = np.ones(len(owners), dtype=bool)
    for initial_slot in range(3):
        home = owners.copy()
        slot = np.full(len(home), initial_slot)
        closed = np.zeros(len(home), dtype=bool)
        for _ in range(6):
            peer = neighbors[home, slot]
            available = (peer < len(core)) & ~closed & complete
            complete &= closed | (peer < len(core))
            peer = np.where(available, peer, home)
            usable = available & (core[peer] == 1)
            complete &= closed | (core[peer] == 1)
            back = reverse[home, slot]
            valid_back = np.where(usable, back, 0)
            if np.any(usable & (neighbors[peer, valid_back] != home)):
                raise ValueError("Nonreciprocal recorded contour")
            local = rows[home, 4 + slot]
            distant = rows[peer, 4 + valid_back]
            swapped = (local & 240) | ((local & 3) << 2) | ((local >> 2) & 3)
            if np.any(usable & (swapped != distant)):
                raise ValueError("Endpoints disagree about the comparison")
            quiet &= ~usable | (local >> 4 != 1)
            home = np.where(usable, peer, home)
            slot = np.where(usable, (valid_back + 1) % 3, slot)
            closed |= usable & (home == owners) & (slot == initial_slot)
        if np.any(complete & ~closed):
            raise ValueError("A certified native face did not close")
    return quiet & complete, complete


def read202(folder, contract):
    receipt = json.loads((LAW / "runs/level202-r3000/level202-central.json").read_text())
    n = receipt["buffered_owners"]
    pins = {}
    def load(name, dtype, shape):
        pins[name] = receipt["inputs_sha256"][name]
        check_file(folder / name, pins[name])
        return np.memmap(folder / name, mode="r", dtype=dtype, shape=shape)
    rows = load("rows.u8", "u1", (n, 48))
    core = load("core-mask.u8", "u1", (n,))
    neighbors = load("neighbors.u32", "<u4", (n, 3))
    reverse = load("reverse.u8", "u1", (n, 3))
    owners = np.flatnonzero((core == 1) & (rows[:, 22] == 1) & (rows[:, 2] == 1) &
                            (rows[:, 29] >= 1) & (rows[:, 29] <= 24) & (rows[:, 30] < 4))
    peer = neighbors[owners, rows[owners, 23]]
    valid = peer < n
    valid[valid] = core[peer[valid]] == 1
    owners, peer = owners[valid], peer[valid]
    measurements = rows[owners]
    quiet_home, complete_home = quiet_faces(owners, neighbors, reverse, rows, core)
    quiet_peer, complete_peer = quiet_faces(peer, neighbors, reverse, rows, core)
    quiet = quiet_home & quiet_peer
    if np.any(measurements[:, 32] > 1):
        raise ValueError("Missing corrected return")
    trials = np.array([[0, 1]] + [t[0] for t in contract["trials"][1:25]])
    dest, direction = trials[measurements[:, 29]].T
    mapping = np.array(contract["chart_action_order"])
    source_port = np.argsort(mapping, axis=1)[measurements[:, 24], dest]
    index = 8 * source_port + 4 * (direction < 0) + measurements[:, 30]
    def count(which):
        bins = np.bincount(index[which], minlength=96)
        hits = np.bincount(index[which & (measurements[:, 32] == 1)], minlength=96)
        return bins.reshape(12, 2, 4), hits.reshape(12, 2, 4)
    coverage = {"considered_endpoint_pairs_in_core": int(len(owners)),
                "all_six_contours_certified": int(np.sum(complete_home & complete_peer)),
                "all_six_contours_free_of_strict_increments": int(quiet.sum())}
    return count(np.ones(len(owners), bool)), count(quiet), coverage, pins


def assess(counts, weights):
    n, k = counts
    if np.any(n <= 0) or np.any(k > n):
        raise ValueError("Missing signed-port or blade setting")
    contrast = weights @ (k[:, 0, :]/n[:, 0, :] - k[:, 1, :]/n[:, 1, :])
    variance_factor = np.sum(weights[:, None, None]**2 / n, axis=(0,1))
    unit = float(contrast[3])
    radius = math.sqrt(ALLOWANCE * variance_factor[3])
    if unit <= radius:
        raise ValueError("The reference sign is unresolved in this population")
    ratios = []
    for first in range(3):
        delta = float(contrast[first:3].sum())
        variance = float(variance_factor[first:3].sum())
        # Invert the fixed-true-ratio concentration test for delta - r*unit.
        a = unit**2 - ALLOWANCE * variance_factor[3]
        b = delta*unit
        c = delta**2 - ALLOWANCE*variance
        root = math.sqrt(b*b-a*c)
        ratios.append({"colour_code_level":first, "estimate":round(delta/unit, 7),
                       "simultaneous_95_interval":[round((b-root)/a, 7), round((b+root)/a, 7)]})
    return {"signed_comparisons": int(n.sum()), "signed_diagonal_contrasts": contrast.tolist(),
            "weak_unit_interval":[unit-radius,unit+radius], "ratios":ratios,
            "counts_12_ports_by_2_signs_by_4_diagonal_blades":n.tolist(),
            "positive_counts_same_order":k.tolist()}


def run(folder13, material202):
    weights = native_weights()[0]["Q"]
    small, contract, pins13 = read13(folder13)
    large, quiet, coverage, pins202 = read202(material202, contract)
    return {"law":"Reciprocal Seam v3", "charge_reference":"Upper weak reference = 0. Unit = measured difference upper minus lower. All ratios are relative code response.",
            "electric_weights_in_source_frame":weights.tolist(), "confidence_family":FAMILY,
            "inputs":{"level13":pins13, "level202":pins202}, "level13":assess(small, weights),
            "level202":assess(large, weights), "level202_contour_coverage":coverage,
            "level202_quiet_at_both_stations":assess(quiet, weights)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level13", type=Path)
    cli.add_argument("level202_material", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.level13, args.level202_material)
    if args.verify:
        if result != json.loads((HERE / "results.json").read_text()):
            raise ValueError("Registered results differ")
    else:
        print(json.dumps(result, indent=2))
