"""Do the independently read mean positions and displacements need three directions?"""

import json
from itertools import product
from math import log, sqrt

import numpy as np

from .rail_motion import FAILURE, LABELS, prefix
from .rail_reconstruction import gram, spatial
from .registration import HERE, digest

PATCH = HERE.parent / "patch_transfer"
GUIDE = HERE.parents[1] / "openwave/row_27/rail_match.json"
SIGN = np.array(list(product((-1, 1), repeat=3)))
HOME = np.eye(11)[[LABELS.index(x) for x in "ABCK"]]
START = np.column_stack([0.25 - SIGN.sum(axis=1) / 16, 0.25 + SIGN / 16]) @ HOME


def frequencies(panel, report, copies):
    """The third change at each separately calibrated exterior seam labels the home."""
    template = np.array(panel["held"])[:, 2]
    by_value = {v: i for i, v in enumerate(report["sorted_bins"])}
    if len(by_value) != 11 or set(by_value) != set(template):
        raise ValueError("lost or duplicate signed placement")
    counts = np.array(report["counts"])[:, [by_value[x] for x in template]]
    assert counts.shape == (8, 11) and (counts.sum(axis=1) == copies).all()
    return counts / copies


def raw_certificate(w, n, trits, path):
    """No rounding to the port alphabet, chart dimension or waveform assumption."""
    trials = np.array(trits, dtype=float)[:, :, 1:]
    size = trials.sum(axis=2)
    assert size.min() > 0
    z = (trials[:, :, 0] - trials[:, :, 1]) / size
    eps = np.sqrt(2 * log(480 / FAILURE) / size) + 1e-10
    y = path @ z / 2
    span = np.ptp(y, axis=0) + (abs(path) @ eps).max(axis=0)
    sampling = np.linalg.norm(span) * sqrt(3 * log(144 / FAILURE) / (16 * n))
    result = {}
    for name, start in (("positions", 0), ("displacements", START)):
        d = SIGN.T @ (w - start) / 8
        # Split Dhat Yhat - D Y into Dhat (Yhat - Y) + (Dhat - D) Y.
        trit = np.linalg.norm(d @ path) * np.linalg.norm(eps) / 2
        sv = np.linalg.svd(d @ y, compute_uv=False)
        lower = sv[-1] - trit - sampling - 1e-9
        result[name] = {
            "singular_values": sv.tolist(),
            "trit_bound": trit,
            "sampling_bound": sampling,
            "third_lower": lower,
        }
    return result


def make():
    inputs = [PATCH / "receipt.json", PATCH / "trits.json", GUIDE]
    data, raw, guide = [json.loads(p.read_bytes()) for p in inputs]
    assert raw["signals_sha256"] == guide["rail_sha256"] and data[
        "trits_sha256"
    ] == digest(inputs[1])
    assert (
        data["manifest"]
        == raw["manifest_sha256"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert (
        data["transfer"]["marks"] == [25, 30]
        and data["transfer"]["preparation"] == "ABCK"
    )
    assert np.array_equal(2 * np.array(data["transfer"]["signs"]) - 1, SIGN)
    path = prefix(guide["edges"])
    n = data["copies"]
    panels = {}
    coordinates = []
    motions = []
    for key, polarity in (("P", 1), ("Q", -1)):
        seam = guide["panels"][key]
        f = frequencies(seam, data["exterior"][key], n)
        trits = raw["outward"][key]
        check = raw_certificate(f, n, trits, path)
        assert (
            check["positions"]["third_lower"] > 0.00918
            and check["displacements"]["third_lower"] > 0.00184
        )
        # Upper dimension and metric coordinates additionally use the discrete signed alphabet.
        g, _ = gram(trits, polarity, guide["edges"])
        x, _ = spatial(g)
        coordinates.append(g)
        positions = f @ x
        change = (f - START) @ x
        motions.append(change)
        bound = (
            np.linalg.norm(np.ptp(x, axis=0)) * sqrt(log(96 / FAILURE) / (2 * n)) + 1e-9
        )
        panels[key] = {
            "seam": seam["tap"],
            "raw": check,
            "signed_material": {
                "start": (START @ x).tolist(),
                "stop": positions.tolist(),
                "mean_displacement": change.tolist(),
                "mean_displacement_per_count": (change / 30).tolist(),
                "mean_displacement_error": bound,
                "minimum_resolved_shift": np.linalg.norm(change, axis=1).min() - bound,
            },
        }
    assert coordinates[0] == coordinates[1]
    error = np.linalg.norm(motions[0] - motions[1], axis=1).max()
    assert error <= sum(
        v["signed_material"]["mean_displacement_error"] for v in panels.values()
    )
    return {
        "source": {
            k: data[k]
            for k in (
                "release",
                "run",
                "seed",
                "shot",
                "manifest",
                "copies",
                "noise_seed",
            )
        },
        "inputs": {p.name: digest(p) for p in inputs},
        "scope": "2a to 2b. Simulated stopped copies on the one-positive G guide. Eight preparations on ABCK and 30 continuing material counts including waits. P and Q use three later electric reads to identify placements. Means, no single-particle path or proper calibration.",
        "risk_rank_both_panels": 2 * FAILURE,
        "risk_including_mean_bounds": 3 * FAILURE,
        "conditions": "Independent shot model per setting, signed bins correctly assigned. Only the upper dimension and positions in the chosen material units need the discrete alphabet.",
        "order": LABELS,
        "contrasts": SIGN.tolist(),
        "panels": panels,
        "largest_difference": error,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
