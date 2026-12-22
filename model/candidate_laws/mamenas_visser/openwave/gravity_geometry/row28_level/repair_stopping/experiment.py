"""Test a stopping rule for uniform triangle refinement using native gateway records."""

import hashlib
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
from mpmath import iv

HERE = Path(__file__).resolve().parent
RER = HERE.parents[6]
sys.path.insert(0, str(RER))
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402
from model.experiments.mamenas_visser_formation.geometry import neighbors  # noqa: E402

ARCHIVE = Path(
    os.environ.get(
        "MV_ARCHIVE",
        "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129",
    )
)
WINDOW = 16384
KINDS = ("opposite_first", "opposite_four", "all_four", "opposite_four_movable")
iv.dps = 60


def sha(data):
    return hashlib.sha256(data).hexdigest()


def load_pinned(name, manifest):
    blob = (ARCHIVE / name).read_bytes()
    assert sha(blob) == manifest["files"][name]["sha256"]
    return json.loads(blob)


def fraction(numerator, denominator):
    return {
        "positive": int(numerator),
        "total": int(denominator),
        "fraction": numerator / denominator if denominator else None,
    }


def expected(m):
    honest_mark = (1 - 2.0**-m) / 2
    quiet = 1 - honest_mark
    return {
        "edge": honest_mark,
        "cell": 1 - quiet**3,
        "neighbor_disagreement": 2 * quiet**3 * (1 - quiet**2),
    }


def cost():
    c = json.loads(
        (RER / "model/candidate_laws/interval_echo/openwave/row_28_acceleration/anchor_calibration/rc_load_source_only_certificate.json").read_text()
    )

    def box(v):
        return iv.mpf([v["lo"], v["hi"]])

    cert = box(c["inputs"]["P"])
    n_price = iv.pi * iv.exp(box(c["fixed_point"]["X"]))
    n201 = 5 * cert * 4**201
    demand = (n_price / n201 - 1) / 3
    share = iv.mpf(1) - (iv.mpf(17) / 32) ** 3
    return {
        "interval_fraction_for_price": str(demand),
        "proposed_fraction": str(share),
        "relative_capacity_error_at_mean_unconformed_mix": str(
            (1 + 3 * share) / (1 + 3 * demand) - 1
        ),
        "nearest_full_log_comparison_not_used_to_choose": True,
    }


def full_census(level, manifest):
    census = load_pinned(f"L{level}.audit.json", manifest)
    seam = census["external_seams"]
    opposite = census["external_AB_minus_histogram_opposite"]
    same = census["external_AB_minus_histogram_same"]
    assert sum(opposite) + sum(same) == seam and seam == 30 * 4**level
    assert census["inconsistent_peer_records"] == 0
    count = sum(opposite[1:])
    density = count / seam
    return {
        "total_edges": seam,
        "opposite_edges": sum(opposite),
        "opposite_and_active_edges": count,
        "opposite_mark_rate": density,
        "four_signs_among_opposite": opposite,
        "all_active_edges": count + sum(same[1:]),
        "mark_binomial_standardized_residual": (density - 15 / 32)
        / math.sqrt((15 / 32) * (17 / 32) / seam),
        "discordant_peer_receipts": census["inconsistent_peer_records"],
        "candidate_would_refine": count > 0,
    }


def count_sample(level, root, manifest):
    face = 4**level
    n = 20 * face
    windows = (
        [(0, n)]
        if level <= 6
        else [(i * face + (face - WINDOW) // 2, WINDOW) for i in range(20)]
    )
    spans = {}
    hashes = {}
    for kind, width in (("gates", 3), ("external", 3), ("internal", 9)):
        path = ARCHIVE / f"L{level}.{kind}"
        assert path.stat().st_size == width * n == manifest["files"][path.name]["bytes"]
        hashes[kind] = hashlib.sha256()
        spans[kind] = np.memmap(path, mode="r", dtype=np.uint8, shape=(n, width))
    accum = {k: {"edge": [0, 0], "cell": [0, 0], "disagreement": [0, 0]} for k in KINDS}
    receipts = labels = movable_total = checked_edges = local_distinct = 0
    uniform_control_violations = [0, 0]
    original = law.port_vectors()[0]
    antipodal = np.all(original[:, None, :] == -original[None, :, :], axis=2)
    for start, length in windows:
        end = start + length
        ns, back = neighbors(root, level, start, end)
        idx = np.arange(start, end)
        inside = (ns >= start) & (ns < end)
        ns_local = np.clip(ns - start, 0, length - 1)
        whole = inside.all(axis=1)
        undirected = inside & (idx[:, None] < ns)
        compared = whole[:, None] & whole[ns_local] & undirected
        for setting in (False, True):
            votes = np.full(length, setting)
            conflicts = np.count_nonzero((votes[:, None] != votes[ns_local]) & compared)
            uniform_control_violations[int(setting)] += int(conflicts)
        raw = {kind: obj[start:end] for kind, obj in spans.items()}
        for kind, arr in raw.items():
            hashes[kind].update(arr)
        gates = raw["gates"].astype(np.uint16)
        ext = raw["external"]
        words = raw["internal"][:, 0].astype(np.uint16) + (
            raw["internal"][:, 1].astype(np.uint16) << 8
        )
        p, q = gates & 15, gates >> 4
        assert np.max(p) < 12 and np.max(q) < 12
        assert np.all(np.diff(np.sort(p, axis=1), axis=1) > 0)
        local_distinct += length
        reciprocal = gates[ns_local, back]
        bad_labels = (reciprocal != ((p << 4) | q)) & inside
        labels += np.count_nonzero(bad_labels)
        bad_receipts = ((ext & 15) != (ext[ns_local, back] & 15)) & inside
        receipts += np.count_nonzero(bad_receipts)
        assert labels == receipts == 0
        own_sector = (words[:, None] >> p) & 1
        peer_sector = (words[ns_local] >> q) & 1
        opposite = own_sector != peer_sector
        pulse = (ext & 15) != 0
        movable = ~antipodal[p, q]
        checked_edges += np.count_nonzero(undirected)
        movable_total += np.count_nonzero(movable & undirected)
        masks = dict(
            opposite_first=opposite & ((ext & 1) != 0),
            opposite_four=opposite & pulse,
            all_four=pulse,
            opposite_four_movable=opposite & pulse & movable,
        )
        for k, mark in masks.items():
            vote = mark.any(axis=1)
            edge_yes = np.count_nonzero(mark & undirected)
            cell_yes = np.count_nonzero(vote & whole)
            diff = np.count_nonzero((vote[:, None] != vote[ns_local]) & compared)
            for field, hits, tot in (
                ("edge", edge_yes, undirected.sum()),
                ("cell", cell_yes, whole.sum()),
                ("disagreement", diff, compared.sum()),
            ):
                accum[k][field][0] += int(hits)
                accum[k][field][1] += int(tot)
    assert local_distinct == sum(sz for _, sz in windows)
    for kind, h in hashes.items():
        if level <= 6:
            assert h.hexdigest() == manifest["files"][f"L{level}.{kind}"]["sha256"]
    return {
        "cells_read": local_distinct,
        "all_have_three_distinct_gateway_ports": True,
        "tested_edges": int(checked_edges),
        "movable_edges": int(movable_total),
        "reciprocal_gateway_failures": int(labels),
        "disagreeing_shared_sign_words": int(receipts),
        "controls_blank_and_all_request_have_interface_disagreements": uniform_control_violations,
        "cut": {
            k: {name: fraction(*values) for name, values in v.items()}
            for k, v in accum.items()
        },
        "sample_sha256": {k: h.hexdigest() for k, h in hashes.items()},
    }


def run():
    manifest = json.loads((ARCHIVE / "manifest.json").read_bytes())
    config = load_pinned("protocol.json", manifest)
    assert sha(Path(law.__file__).read_bytes()) == config["candidate_sha256"]
    root = (np.array(config["root_neighbor"]), np.array(config["root_reciprocal_slot"]))
    scores = []
    for level in (0, 1, 2, 6, 12, 13):
        census = full_census(level, manifest)
        sample = count_sample(level, root, manifest)
        if level <= 6:
            assert (
                census["opposite_and_active_edges"]
                == sample["cut"]["opposite_four"]["edge"]["positive"]
            )
        scores.append({"level": level, "all": census, "raw": sample})
    r = iv.mpf(17) / 32
    return {
        "candidate_sha256": config["candidate_sha256"],
        "archive_manifest_sha256": sha((ARCHIVE / "manifest.json").read_bytes()),
        "expected": {"one_comparison": expected(1), "four_comparisons": expected(4)},
        "max_probability_ever_stops": str(r**30 / (1 - r**90)),
        "ever_stop_bound_distinct_only_at_verified_root": str(
            r**30 + r**24 / (1 - r**72)
        ),
        "log10_stop_bound_202_without_distinct_ports": str(
            6 * (iv.mpf(4) ** 202) * iv.log10(r)
        ),
        "log10_stop_probability_fresh_level_202": str(
            30 * (iv.mpf(4) ** 202) * iv.log10(r)
        ),
        "relative_to_continuous_source": cost(),
        "levels": scores,
    }


def portable(x):
    if isinstance(x, dict):
        return {str(k): portable(v) for k, v in x.items()}
    if isinstance(x, list):
        return list(map(portable, x))
    if isinstance(x, float):
        return float(f"{x:.11g}")
    return x


if __name__ == "__main__":
    result = portable(run())
    receipt = HERE / "results.json"
    if "--write" in sys.argv:
        receipt.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(receipt.read_bytes())
    print("Prediction", result["expected"]["four_comparisons"])
    for level in result["levels"]:
        c = level["all"]
        r = level["raw"]["cut"]["opposite_four"]
        print(
            level["level"],
            c["opposite_and_active_edges"],
            c["total_edges"],
            c["opposite_mark_rate"],
            r["cell"]["fraction"],
            r["disagreement"]["fraction"],
        )
    print("Ever-stop bound", result["max_probability_ever_stops"][:28])
    print("Price comparison", result["relative_to_continuous_source"])
