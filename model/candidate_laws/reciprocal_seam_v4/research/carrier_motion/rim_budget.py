"""An exposure requirement on one measured Level 202 exchange register.

Freeze the sign/occupation apparatus of exterior_bins. Predict the loss
of the mean log count from two exterior readings alone. A separate range
calibration is necessary to infer any physical change of the boundary.
"""

import json
from itertools import product
from math import log

import numpy as np

from ...openwave.row_26 import blind_bins
from ...openwave.row_26 import exterior_bins as bins
from ...openwave.row_26 import exterior_pair as ep
from . import registration, rim_time

HERE = registration.HERE
n = bins.h.n
SCALE = 2**20
DEN = 20 * SCALE
ARM = 1 / 32  # hypothetical d/rho in the independent comparison
TOL = 1e-6  # absolute error per exterior rate per preparation
BLANK = np.array([4, 2, 1, 1]) / 8


def launches():
    directions = ep.differences()
    output = {"blank": 0 * n.ID, "plus_F": directions["F"]}
    output["minus_F"] = -output["plus_F"]
    output["matched_control"] = 256 * directions["minus_V0"]
    for mat in output.values():
        assert np.array_equal(mat, mat.round())
        assert mat.trace() == 0
        assert 20 * (abs(mat.real) + abs(mat.imag)).sum(axis=1).max() < SCALE
        ep.check(mat)
    return output


def observe(mat):
    """Use integer-scaled input and dyadic projectors, including the B visit."""
    out = np.zeros(8, dtype=np.int64)
    both = np.zeros((4, 4), dtype=np.int64)
    equal = odd = 0
    prepared = SCALE * n.ID + 20 * mat
    for i, bits in enumerate(product((0, 1), repeat=5)):
        trial = prepared.copy()
        for step, (arm, sign) in enumerate(zip((1, 3, 0, 2, 4), bits, strict=True)):
            if step == 2:
                trial = n.B @ trial @ n.B.conj().T
            p = n.P[arm] if sign else n.ID - n.P[arm]
            trial = p @ trial @ p
        scores = trial.diagonal()
        assert np.array_equal(scores, scores.real) and min(scores.real) >= 0
        # Keep enough digits for conditional terminal probabilities.
        assert np.array_equal(1024 * scores.real, np.rint(1024 * scores.real))
        for word, count in zip(n.WORDS, (1024 * scores.real).astype(int), strict=True):
            equal += int(count) * int(word[0] == word[1])
            odd += int(count) * bits[2]
            out[bins.read(i, word)] += count
            # Matched terminal variant using only exterior bits for its letter.
            symbol = blind_bins.decode(
                *bits[:3], bits[4], word[0] // 4, word[4] // 4, word[5] // 4
            )
            c = next(j for j, block in enumerate(bins.BINS) if i in block)
            both[c, symbol] += count
    assert out.sum() == 1024 * DEN and min(out) > 0
    assert (both > 0).sum(axis=1).tolist() == [4, 2, 1, 1]
    assert np.array_equal(both.sum(axis=1), np.add.reduceat(out, [0, 4, 6, 7]))
    return out, (equal, odd), both


def blind_loss(before, after):
    """No classes, exchange parameters or conditional labels enter this reader."""
    e, o = (np.array(after) - np.array(before)) / (1024 * DEN)
    loss = float(9 * (53 * e + 42 * o) / 40)
    err = 9 * (53 + 42) * 2 * TOL / 40
    r = ARM**2 / 12
    return {
        "relative_loss": loss,
        "rate_allowance_in_loss": err,
        "short_chord_allowance": r,
        "remaining_relative_margin": loss - err - r,
        "area_ratio_upper_if_calibrated": (1 - loss + err) / (1 - r),
    }


def compare(records, predicted):
    labels, ends, both = records
    p = np.add.reduceat(labels, [0, 4, 6, 7]) / (1024 * DEN)
    q0 = 1.25 * log(2)
    q = float((2 * p[0] + p[1]) * log(2))
    gap = float(p @ np.log(p / BLANK))
    gain = float(BLANK @ np.log(BLANK) - p @ np.log(p))
    assert abs(q0 - q - gap - gain) < 1e-14
    assert abs((1 - q / q0) - predicted["relative_loss"]) < 1e-14
    return {
        "eight_numerators": labels.tolist(),
        "class_and_independently_written_letter": both.tolist(),
        "end_equal_odd_numerators": list(ends),
        "blind_forecast": predicted,
        "class_probabilities": p.tolist(),
        "interior_gain_nats": gain,
        "mean_log_count_nats": q,
        "excess_if_class_reweighted_nats": -gap,
        "interior_only_margin_after_short_chords_nats": gain - q0 * ARM**2 / 12,
    }


def plane(stops, loss):
    # Recover the span of the 15 stopped survey ranges by polarization.
    sq = np.zeros((6, 6), dtype=int)
    for key, val in stops["squares"].items():
        i, j = (int(x) - 1 for x in key)
        sq[i, j] = sq[j, i] = val
    gram = sq[0, 1:, None] + sq[0, None, 1:] - sq[1:, 1:]
    assert np.linalg.matrix_rank(gram) == 2
    assert np.linalg.eigvalsh(gram).min() > -1e-10
    metrics = []
    for amplitude in (10.5 * loss, 0.0, -10.5 * loss):
        assert abs(amplitude) < 0.5
        metrics.append(
            {
                "amplitude": amplitude,
                "volume_ratio": 1.0,
                "equatorial_ratio": 1.0,
                "area_ratio": 1 - 2 * amplitude / 21,
                "polar_transverse_ratio": (1 - 2 * amplitude / 7) ** 0.5,
            }
        )
    return {
        "scope": "The stopped field controls supply a plane in the holder 6 calibration. The three rest metrics are supplied alternatives on that plane. No changing clock or area is read from the stopped field.",
        "twice_gram": gram.tolist(),
        "metrics": metrics,
    }


def make():
    survey = bins.OUT.parents[1] / "row_27" / "guide_scale.json"
    files = [bins.h.c.INPUTS, bins.OUT, HERE / "rim_time.json", survey, blind_bins.OUT]
    design, rule, tag, geometry, seven = [json.loads(f.read_bytes()) for f in files]
    assert geometry["manifest"] == seven["manifest"] == tag["manifest"]
    assert seven["bins"] == rule["bins"]
    stopped = geometry["entries"]["1235"]
    assert stopped["owners"] == tag["holders"]["1235"]
    assert (
        design["manifest"] == rule["manifest"] == tag["manifest"] == rim_time.MANIFEST
    )
    assert tuple(map(tuple, rule["bins"])) == bins.BINS
    data = {name: observe(mat) for name, mat in launches().items()}
    assert (data["blank"][0] == 1024 * DEN // 8).all()
    assert np.isin(data["blank"][2], [0, 1024 * DEN // 8]).all()
    forecasts = {k: blind_loss(data["blank"][1], y[1]) for k, y in data.items()}
    return {
        "scope": "2a and 2b. Simulated sharp sign and terminal trials on the same six holders. No survey result is supplied by the rate comparison. The proper chord ratio and conditional access are hypotheses.",
        "release": tag["release"],
        "entry": "1235",
        "holders": tag["holders"]["1235"],
        "manifest_sha256": tag["manifest"],
        "sha256": {f.name: registration.digest(f) for f in files},
        "scale": SCALE,
        "denominator": 1024 * DEN,
        "per_rate_allowance": TOL,
        "declared_arm_over_rho": ARM,
        "range_test": plane(stopped, forecasts["plus_F"]["relative_loss"]),
        "trials": {k: compare(r, forecasts[k]) for k, r in data.items()},
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
