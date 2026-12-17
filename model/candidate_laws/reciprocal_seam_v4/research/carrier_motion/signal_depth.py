"""Two timing settings per end. Retain the original scale before taking ratios.

The comparison with w=1/2 is blind on one diameter in its own rest frame.
A second reference at w=4/5 gives a signed measurement of the same depth.
"""

import json
from fractions import Fraction as F
from math import log

import numpy as np

from . import signal_reader as sr
from .registration import digest

TIMES = (1, 2)
HALF = F(1, 2)
SECOND = F(4, 5)
SUCCESS = F(3, 32)


def depth(w):
    return log(float(w / (1 - w))) / 2


def coefficient(v, w):
    return SUCCESS**2 * (v + w - 2 * v * w) / 2


def prediction(cal, v, w):
    # Success of each tap is unchanged on the diameter. Cal contains
    # the measured laws for blank, single and two occupied inputs.
    q = SUCCESS
    u = coefficient(v, w)
    m = np.array([(1 - q) ** 2, q * (1 - q), q * (1 - q), q * q - u, u], dtype=object)
    return (m @ cal.reshape(5, -1)).reshape(7, 7)


def one_step(cal, hist, end):
    # The first opportunity on a self trial measures the absolute tap
    # success. It is present at both ends in a fixed known proportion.
    own = sr.local(cal, end)
    first = hist[..., 0].diagonal()
    m = first / own[3, 0]
    k = TIMES[end]
    x, y, s, t = own[1:, k]
    base = x * m[:, None] + y * m[None, :] + (s - x - y) * np.outer(m, m)
    other = (hist[..., k] - base) / (t - s)
    return m, other


def controls(meta, cal, raw):
    q = np.vectorize(F, otypes=[object])(cal)
    origin = prediction(q, HALF, HALF)
    reference = prediction(q, SECOND, HALF)
    r = []
    for t in range(-3, 4):
        odds = F(4) ** t
        w = odds / (1 + odds)
        assert np.array_equal(origin, prediction(q, HALF, w))
        test = prediction(q, SECOND, w)
        term = sr.local(test - reference, 0)[1]
        other = sr.local(test - reference, 1)[2]
        assert term == 32 * other and HALF + F(160, 3) * term / SUCCESS**2 == w
        r.append(
            {
                "w": str(w),
                "signed_distance": depth(w),
                "first_A_5_change": str(term),
                "first_E_9_change": str(other),
            }
        )
    i, j = [meta["panels"][0].index(s) for s in ("0.3", "6.3")]
    assert np.array_equal(raw[0, i, i], raw[0, i, j])
    exact = {}
    for left, v in ((i, HALF), (j, SECOND)):
        for right, w in ((i, HALF), (j, SECOND)):
            a = prediction(q, v, w)
            exact[f"{v} vs {w}"] = str(coefficient(v, w))
            assert np.max(abs(a.astype(float) - raw[0, left, right])) < 6e-15
    return {
        "balanced_vs_six": {
            "u": exact,
            "d": depth(SECOND),
            "all_joint_probabilities_unchanged_at_balanced": True,
            "self_trial_change": float(abs(raw[0, j, j] - raw[0, i, i]).max()),
            "filtered_fixed_reference_change": float(
                abs(raw[1, i, j] - raw[1, i, i]).max()
            ),
            "direct_tap": str(SUCCESS),
            "filtered_taps": [
                str(SUCCESS * (1 - 3 * (1 + w) / 8)) for w in (HALF, SECOND)
            ],
        },
        "calculated_diameter": r,
    }


def run():
    meta, cal, (early,) = sr.load()
    start = meta["panels"][0].index("0.3")
    names = meta["panels"][0][start:]
    records = early[:, start:, start:]
    out = []
    for end in (0, 1):
        for bank, joint in enumerate(records):
            own = sr.local(joint, end)
            m, u = one_step(cal, own, end)
            pair = np.outer(m, m)
            w = np.stack(
                [
                    np.outer(1 - m, 1 - m),
                    np.outer(m, 1 - m),
                    np.outer(1 - m, m),
                    pair - u,
                    u,
                ],
                axis=2,
            )
            check = sr.recover(sr.local(cal, end), own)
            cross = sr.cosh(u)
            out.append(
                {
                    "end": end,
                    "bank": bank,
                    "first_writes": [
                        meta[("clock_A", "clock_E")[end]][k] for k in (0, TIMES[end])
                    ],
                    "success": m.round(10).tolist(),
                    "max_success_error": float(abs(m[:, None] - check["left"]).max()),
                    "max_cosh_error": float(abs(cross - sr.cosh(check["other"])).max()),
                    "max_joint_error": float(abs(sr.joint(w, cal) - joint).max()),
                    "zero_to_six_cosh": float(cross[0, 12]),
                    "zero_to_six_u": float(u[0, 12]),
                }
            )
    return {
        "manifest_sha256": meta["manifest_sha256"],
        "first_sha256": digest(sr.SOURCE),
        "names": names,
        "inference": out,
        **controls(meta, cal, early),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
