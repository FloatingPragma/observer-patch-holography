"""Single colour sightings on the same seven-holder registration as meetings."""

import json
from fractions import Fraction as F
from math import sqrt

import numpy as np

from . import aligned, all_sources, ends, four_sources, meetings
from . import meeting_source as source
from .registration import digest

LABELS = "ABCDEFG"
TEAMS = {
    "BD": ("B1", "D1", "B2", "B3", "D3", "B5"),
    "ACE": ("A1", "C1", "E1", "C2", "A3", "C5"),
}
SCALE = np.array([aligned.B / sqrt(3), aligned.B, ends.HEIGHT])
# Chosen from the tables to cancel the two tangential motions from 5 to 7.
NORMAL = np.array([0, 1, 5, 1, 0, 1, 3])


def geometry(archive):
    sites = []
    for opposite, bank in enumerate(ends.calibration()[:2]):
        frame = four_sources.frame(
            source.inspect(archive), source.FORK, bank, bool(opposite)
        )
        # The teams keep their own origins C and B and their outward axes.
        relative = frame / SCALE
        whole = np.rint(relative).astype(np.int64)
        np.testing.assert_allclose(relative, whole, rtol=0, atol=1e-11)
        sites.append(whole)
    a, b = sites
    assert np.array_equal(b, a[1] - a)
    # The three arms from B have equal lengths. Their in-plane
    # projections add to zero and all three have nonzero normal part.
    steps = (a[[0, 2, 5]] - a[1]) * SCALE
    c = 1 / sqrt(5)
    np.testing.assert_allclose(
        steps @ steps.T, (1 + c) * np.eye(3) - c, atol=1e-11, rtol=0
    )
    return a, b


def counts(fork, key):
    # Select seven one-marker preparations and mutually exclusive outcomes.
    # No modified evolution and no postselection on the terminal events.
    words = 1 << np.arange(6, -1, -1)
    blocks = []
    for q in fork["trials"]:
        den = q["unit"] ** (2 if key == "terminal" else 1)
        block = np.array(q[key], dtype=np.int64)[np.ix_(words, words)]
        assert np.all(block.sum(axis=1) == den) and np.all(block.sum(axis=0) == den)
        whole, rem = np.divmod(64 * block, den)
        assert not rem.any()
        blocks.append(whole)
    return np.stack(blocks)


def strings(a):
    return np.vectorize(str)(a).tolist()


def calibrate(rows):
    scale = 64 // np.gcd.reduce(rows, axis=1)
    integer = (rows * scale[:, None]) // 64
    assert np.array_equal(64 * integer, rows * scale[:, None])
    det, inv = all_sources.inverse(integer)
    return scale, integer, int(det), inv * scale


def observe(table, team):
    # rows are the six terminal yes/no tests accessible to one team
    return np.array([table[int(n), ..., LABELS.index(k)] for k, n in TEAMS[team]])


def readout(table, team):
    six = observe(table[:6], team)
    rows = np.vstack([np.full(7, 64), six])
    scale, integer, det, decoder = calibrate(rows)
    gain = abs(decoder[:, 1:]).sum(axis=1)
    assert max(gain) == 9
    return decoder, {
        "readings": list(TEAMS[team]),
        "scale": scale.tolist(),
        "rows": integer.tolist(),
        "determinant": det,
        "decoder": strings(decoder),
        "max_gain": int(max(gain)),
    }


def motion(table, site):
    # x,y,z at five and mean v per matched write between five and seven.
    # Both are expectations over terminal trials on fresh copies.
    moment = table @ site
    dx = moment[7] - moment[5]
    rows = np.vstack([np.full(7, 64), moment[5].T, dx.T])
    scale, integer, det, inv = calibrate(rows)
    factors = scale.copy()
    factors[4:] *= 2
    inv[:, 4:] *= 2
    assert det == -42467328
    assert np.array_equal((inv / factors) @ integer, np.eye(7, dtype=int))
    changes = []
    for col in (inv / factors)[:, 4:].T:
        den = np.lcm.reduce([v.denominator for v in col])
        change = (col * den).astype(np.int64)
        # Choose a single common stationary comparison and allow both signs.
        assert not change.sum() and abs(change).max() <= 43
        changes.append(change)
    directions = np.array(changes)
    assert not (directions @ moment[5]).any()
    assert np.array_equal(directions @ dx, np.diag([1152, 1152, 288]))
    gain = max(abs(inv[:, 1:]).sum(axis=1))
    return inv, {
        "scale": factors.tolist(),
        "rows": integer.tolist(),
        "determinant": det,
        "decoder": strings(inv),
        "max_gain": str(gain),
        "perturbations_of_43_each": directions.tolist(),
    }


def trial(kernel, sites, teams, inv, weight):
    total = int(weight.sum())
    observed = weight @ kernel
    xs = {}
    receipts = {}
    # The first end has the ports at A,C,E,F,G, with C as origin.
    # F and G share their calibration but no terminal results.
    frames = {"ACE": sites[0], "BD": sites[1]}
    for team, decoder in teams.items():
        # Scoring is blind to the mixture and to all later readings.
        given = observe(observed[:6], team)
        estimated = decoder @ np.r_[64 * total, given] / 64
        forecast = estimated @ kernel[6:]
        assert np.array_equal(forecast, observed[6:])
        xs[team] = (estimated @ kernel) @ frames[team]
        receipts[team] = given.tolist()
    x = xs["ACE"]
    assert np.array_equal(x + xs["BD"], np.tile(64 * total * sites[0][1], (9, 1)))
    kin = np.array([F(1), *(x[5] / (64 * total)), *((x[7] - x[5]) / (128 * total))])
    assert np.array_equal((inv @ kin) * total, weight)
    return {
        "launch": weight.tolist(),
        "denominator": 64 * total,
        "inputs": receipts,
        "terminal": observed.tolist(),
        "means": x.astype(int).tolist(),
        "position_velocity": strings(kin[1:]),
    }


def run():
    archive, rec = meetings.read()
    sites = geometry(archive)
    table = counts(rec["fork"], "terminal")
    watched = counts(rec["fork"], "monitored")
    assert np.array_equal(table[1:5, 1], table[1:5, 2])
    assert np.array_equal(watched[1:, 1], watched[1:, 2])
    assert tuple(table[5, 1:3, 1]) == (4, 20)
    assert np.array_equal(table[5, 1] + table[5, 2], table[5, 3] + table[5, 5])
    assert not np.array_equal(table[7, 1] + table[7, 2], table[7, 3] + table[7, 5])
    readers = {}
    teams = {}
    for name in TEAMS:
        teams[name], readers[name] = readout(table, name)
    inv, kinematics = motion(table, sites[0])
    shifts = np.array(kinematics["perturbations_of_43_each"])
    controls = [
        NORMAL,
        *np.eye(7, dtype=int),
        np.ones(7, dtype=int),
        *(43 + shifts),
        *(43 - shifts),
        np.array([0, 1, 1, 0, 0, 0, 0]),
        np.array([0, 0, 0, 1, 0, 1, 0]),
    ]
    examples = [trial(table, sites, teams, inv, w) for w in controls]
    return {
        "manifest_sha256": archive["manifest_sha256"],
        "collider_sha256": digest(meetings.RECEIPT),
        "order": LABELS,
        "input_words": (1 << np.arange(6, -1, -1)).tolist(),
        "scales": SCALE.tolist(),
        "frames": [x.tolist() for x in sites],
        "readers": readers,
        "kinematics": kinematics,
        "examples": examples,
        "which_colour_every_visit": (NORMAL @ watched).tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
