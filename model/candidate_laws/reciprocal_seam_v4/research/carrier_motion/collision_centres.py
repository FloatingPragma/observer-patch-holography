"""Do both teams see the same distances when one receiver changes its centre?

The fit has no access to the applied angle, one-arm amplitudes, source
choices or inferred positions of the earlier material experiment.
"""

import json
from fractions import Fraction as F
from itertools import permutations

import numpy as np

from . import collision_space as cs
from . import contrast_bounds as cb
from .registration import digest

PILOTS = ("F5", "E5", "F3", "F3i")
ETA = np.diag([1, -1, -1, -1])


def cardinal(count, grid, tags):
    _dark, hits = count
    v = cs.fit(count, cs.SHARED, tags)
    j = tags.index("F5")
    # The pilot has the same success probability on the two arms of
    # this detector. Every other survival rate comes from a pilot pair.
    rates = np.stack((hits[:, j], hits[j, :])) / np.sqrt(float(grid) * hits[j, j])
    return np.concatenate((rates[:, :, None], rates[:, :, None] * v), axis=2)


def position(v):
    return v[..., 1:] / v[..., :1]


def determinant(rows):
    result = cb.ZERO
    for p in permutations(range(4)):
        term = cb.ONE
        for j, k in enumerate(p):
            term = term * rows[j][k]
        inversions = sum(j > k for i, j in enumerate(p) for k in p[i + 1 :])
        result = result - term if inversions % 2 else result + term
    return result


def signature(dark, tags, grid):
    # Multiply every unconditional probability by 2^12 to report a
    # determinant near unit scale. Two separately rounded patterns.
    ix = [tags.index(f"{i}.7") for i in range(4)]
    tol = F(2, grid)
    table = [
        [cb.ball(F(int(dark[j, k]) * 4096, grid), tol * 4096) for k in ix] for j in ix
    ]
    return determinant(table).report()


def delay_test(p, grid):
    # Raw probabilities of the alternating patterns at (3,3), (3,7)
    # and (7,7). A common factor multiplying the late cut must keep it
    # below the early cut in every direction. No clock assumption here.
    rows = []
    for j in range(0, len(p), 2):
        a, b, c = (
            cb.ball(F(int(x), grid), F(2, grid))
            for x in (p[j, j], p[j, j + 1], p[j + 1, j + 1])
        )
        gap = b.square() - a * c
        limit = a / (b + gap.root())
        interval = a - b - b + c
        rows.append(
            {
                "difference_norm_over_four": [float(interval.lo), float(interval.hi)],
                "late_factor_ceiling": limit.report(),
            }
        )
    return rows


def old_filters(homogeneous, raw):
    # First team, fixed F5 polar axis and positive F3 orientation.
    # DF keeps both sites while a single random tap keeps half the rate.
    rates = homogeneous[0, :, :1]
    y = homogeneous[0][:, [3, 1, 2]]
    expected = np.stack((rates + y, rates - y), axis=-1)
    earlier = json.loads(cs.kin.FILE.read_bytes())
    assert digest(cs.kin.FILE) == raw["launches_sha256"]
    obs = np.array([r["DF"] for r in earlier["records"]])[:, :, :, :2].reshape(-1, 3, 2)
    obs = obs / earlier["mark_copies"]
    return {
        "frequencies": int(obs.size),
        "max_error": float(abs(expected - obs).max()),
        "six_second_polarity": obs[12:14, 0, 1].tolist(),
        "six_predicted": expected[12:14, 0, 1].tolist(),
        "six_worst_gap_at_0.002": float(obs[13, 0, 1] - obs[12, 0, 1] - 0.004),
    }


def run():
    raw = json.loads(cs.FILE.read_bytes())
    tags, grid = raw["settings"], raw["grid"]
    first = tags.index("0.3")
    shared = [tags.index(k) for k in PILOTS]
    tapes = [
        cs.tape(t["joint"], raw["masks"]) for t in (raw["trials"][0], raw["filtered"])
    ]
    a, b = [cardinal(t, grid, tags) for t in tapes]
    # Four common pilot readings, on the left arm only. The old four
    # without F3i lie on x+z=1 in the first team's convention.
    change = np.linalg.solve(a[0, shared], b[0, shared])
    check = change @ ETA @ change.T
    ratio = check[0, 0]
    assert ratio > 0
    recovered = b[:, first:] @ np.linalg.inv(change)
    original = a[:, first:]
    points = position(original)
    rev = position(recovered)
    span = 4 * cs.clock()

    def velocity(x):
        return (x[:, 1::2] - x[:, ::2]) / span

    own = position(b[:, first:])
    predicted = position(original @ change)
    rates = [t[0][first:, first:] / grid for t in tapes]
    total = [t[1][first:, first:] / grid for t in tapes]
    conv = [p / np.sqrt(np.outer(p.diagonal(), p.diagonal())) for p in rates]
    optical = np.arccosh(np.maximum(1, conv[0]))
    pred = cs.expected(*predicted)
    err = abs(pred - rates[1] / total[1])
    direct = abs(cs.pair_distances(own[0]) - cs.pair_distances(points[0]))
    wrong = abs(rates[1] / total[1] - cs.expected(*points))
    delayed = delay_test(tapes[0][0][first:, first:], grid)
    # The centre in the original frame is the input whose image is zero.
    centre = np.linalg.inv(change)[0]
    x = centre[1:] / centre[0]
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "trial_sha256": digest(cs.FILE),
        "pilots": PILOTS,
        "change_row_vectors": cs.clean(change),
        "new_centre_in_first": cs.clean(x),
        "determinant_scale": float(ratio),
        "lorentz_residual": float(abs(check - ratio * ETA).max()),
        "unused_pilot_error": float(abs((a @ change - b)[:, tags.index("D3")]).max()),
        "minimum_two_marks_filtered": float(total[1].min()),
        "max_position_error": float(abs(rev - points).max()),
        "max_velocity_error": float(abs(velocity(rev) - velocity(points)).max()),
        "max_local_velocity_error": float(
            abs(velocity(predicted) - velocity(own)).max()
        ),
        "max_absolute_probability_error": float(abs(rates[1] - ratio * rates[0]).max()),
        "max_conditional_error": float(err.max()),
        "max_conditional_error_no_change": float(wrong.max()),
        "max_change_in_local_squared_range": float(direct.max()),
        "max_cosh_distance_error": float(abs(conv[1] - conv[0]).max()),
        "scaled_determinants": [signature(t[0], tags, grid) for t in tapes],
        "optical_radial_echo_R_over_c": cs.clean(
            2 * np.arctanh(np.linalg.norm(points[0, ::2], axis=1))
        ),
        "optical_separation_by_case": cs.clean(optical[::2, 1::2].diagonal()),
        "raw_cut_test": delayed,
        "polarities": old_filters(original, raw),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
