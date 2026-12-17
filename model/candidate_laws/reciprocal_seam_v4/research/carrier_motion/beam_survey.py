"""Reconstruct the visible cosine modes without assigning a physical area.

Everything in the inversion comes from the recorded yes/no frequencies.
Exact rational identities and support are checked in test_beam_survey.py.
"""

import json
from hashlib import sha256
from math import comb, pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
RATES = HERE / "beam_survey_rates.json"
METER = HERE / "beam_parity_score.json"
RATES_SHA = "8b234bdd0badf41f307485f8e6f9ce206624361f9b40a7b4f81d97863287fe6d"
METER_SHA = "3b57543d76e18e79b30a67041e22dc4bd960c0f63e08eeb3920ef3fc506b8038"


def rounded(a):
    return np.round(np.array(a), 9).tolist()


def passive(t):
    # Product of uncentred signs is +1 on a match and -1 otherwise.
    # Subtract the unprobed mean squared, then divide by blank variance.
    return (9 * np.array(t["match"]) - 5) / 4


def survey(C):
    assert abs(C[0] - np.eye(3)).max() < 1e-11
    M = (C + C.transpose(0, 2, 1)) / 2
    # If the three readings were a complete normalized cosine, this
    # positive defect would vanish. No principal phase is used here.
    defect = (M[0] + M[2]) / 2 - M[1] @ M[1]
    # Convert tr T_k to tr x^k and fit the monic cubic by removing x=1.
    seq = np.trace(M, axis1=1, axis2=2)
    power = np.array(
        [
            sum(comb(k, j) * seq[abs(k - 2 * j)] for j in range(k + 1)) / 2**k
            for k in range(8)
        ]
    )
    mom = power[:-1] - power[1:]
    H = np.stack([mom[j : j + 4] for j in range(4)])
    poly = np.r_[np.linalg.solve(H[:3, :3], -H[:3, 3]), 1.0]
    assert np.linalg.eigvalsh(H[:3, :3])[0] > 0.01
    assert abs(poly @ H @ poly) < 1e-11
    x = np.sort(np.r_[np.polynomial.polynomial.polyroots(poly), 1.0])[::-1]
    theta = np.arccos(x)
    Q = np.cos(np.outer(np.arange(len(M)), theta))
    blocks = np.linalg.solve(Q[:4], M[:4].reshape(4, -1)).reshape(4, 3, 3)
    errs = abs(np.einsum("kn,nij->kij", Q, blocks) - M)
    eig = np.linalg.eigvalsh(blocks)
    assert max(abs(eig[:, 0])) < 1e-10 and min(eig[:, 1]) > 0.07
    assert errs.max() < 1e-10
    tr = np.trace(blocks, axis1=1, axis2=2)
    ranks = np.sum(eig > 1e-7, axis=1)

    def heat(s, m):
        return (4 * pi * s) ** 1.5 * (np.exp(-s * theta**2) @ m)

    scales = (1 / 16, 1 / 4)
    return {
        "G_after_one": rounded(C[1, 0, 0]),
        "reciprocity_GH": rounded(C[1, 0, 1] - C[1, 1, 0]),
        "cosine_defect_trace": rounded(np.trace(defect)),
        "polynomial_ascending": rounded(poly),
        "cosines": rounded(x),
        "ranks": ranks.tolist(),
        "visible_weights": rounded(tr),
        "smallest_nonzero_eigenvalue": rounded(eig[:, 1].min()),
        "held_error_below_1e-10": bool(errs[8:].max() < 1e-10),
        "raw_three": rounded([heat(s, tr) for s in scales]),
        "completed": rounded([heat(s, ranks) for s in scales]),
        "cosine_one_weight": rounded(blocks[0]),
    }


def make():
    assert sha256(RATES.read_bytes()).hexdigest() == RATES_SHA
    assert sha256(METER.read_bytes()).hexdigest() == METER_SHA
    raw = json.loads(RATES.read_bytes())
    meter = json.loads(METER.read_bytes())
    assert raw["manifest_sha256"] == meter["manifest_sha256"]
    assert raw["plane"] == meter["inputs"]["matched_sources.json"]
    assert raw["probe"] == meter["inputs"]["beam_probe_contact.json"]
    readings = raw["trials"]
    data = {}
    blank = passive(readings["blank"])
    for arm in ("selected", "remaining", "blank"):
        t = readings[arm]
        C = passive(t)
        assert np.max(abs(np.array(t["no_kick"]) - 1 / 3)) < 1e-12
        expected = -(8 / 15) * (C - blank)
        res = np.array(t["pulse"]) - 1 / 3
        assert (
            np.max(abs(res - np.array([0.5, 0.5, 1])[:, None, None, None] * expected))
            < 1e-12
        )
        data[arm] = {**survey(C), "G_pi": rounded(res[2, 1, 0, 0] + 1 / 3)}
    assert (
        np.max(
            abs(
                2 * passive(readings["selected"])
                + passive(readings["remaining"])
                - 3 * blank
            )
        )
        < 1e-12
    )
    held = {}
    for tag in ("both", "opposite", "GHI_only", "BFA_only"):
        a, b = [readings[tag + s] for s in "+-"]
        actual = a["pulse"][2][0][0][0] - b["pulse"][2][0][0][0]
        comparison = passive(a)[0, 0, 0] - passive(b)[0, 0, 0]
        assert abs(actual + 8 * comparison / 15) < 1e-12
        pred = {}
        for site, rx in meter["receivers"].items():
            # Independently forecast the booked response from terminal
            # H-vacancy frequencies reconstructed at A and C at eight.
            pred[site] = (
                -0.3 * rx["transfers"][tag]["observed"] / rx["switch_coefficient"]
            )
            assert abs(pred[site] - actual) < 4e-6
        held[tag] = {
            "measured_G_pi_difference": rounded(actual),
            "from_H_vacancy": {k: rounded(v) for k, v in pred.items()},
        }
    tests = {}
    for name in ("raw_three", "completed"):
        a, b = np.array(data["selected"][name]) - data["remaining"][name]
        tests[name] = {
            "I_differences": rounded([a, b]),
            "volume_estimate_difference": rounded(2 * a - b),
            "Dirichlet_estimate_difference": rounded(2 * (a - b) / sqrt(pi / 16)),
        }
    return {
        "scope": "Isolated GHI, two continuing writes per cycle. Principal frequencies in cycle units for Gaussian tests. No measured proper area or lapse.",
        "rates_sha256": RATES_SHA,
        "meter_sha256": METER_SHA,
        "manifest_sha256": raw["manifest_sha256"],
        "arms": data,
        "filtered_difference": tests,
        "s": [1 / 16, 1 / 4],
        "held": held,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
