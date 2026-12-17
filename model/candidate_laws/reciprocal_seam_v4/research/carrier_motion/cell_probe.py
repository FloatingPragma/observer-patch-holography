"""Colour turns during a free charge release, Level 202 registration 1235.

The sampler uses no spatial coordinates. Only the experimental preparation
sees the mouth names and the true dates. Even the terminal holder is
summed out in every moving comparison.
"""

import json
from functools import cache
from itertools import combinations
from math import pi, sqrt

import numpy as np

from ... import charts
from . import axis_tapes as t
from . import axis_words as w
from . import cell_clock

D = 60
PHASE = np.arange(2 * D) * pi / D
N = 2**45
N_FINE = 2**40
PAIRS = list(combinations(range(7), 2))
# Distinct independent home origins and reference choices.
ANCHORS = ((6, 2, 1, 0), (0, 1, 2, 4))


def weights():
    j = np.arange(1, 2 * D)
    a = np.r_[
        -(2 * D * D + 1) / 6, (-1.0) ** (j + 1) / (2 * np.sin(j * pi / (2 * D)) ** 2)
    ]
    assert abs(a.sum()) < 1e-9 and abs(abs(a).sum() - D**2) < 1e-9
    return a


def adj(z):
    return z.conj().swapaxes(-1, -2)


@cache
def word(p):
    """Five commutators. No occupied neutral stock is rotated at release."""
    pairs = charts._opposites()

    def factor(m, theta, sign):
        return charts.pulse(pairs[m], sign * theta) @ charts.pulse(m, theta)

    d = np.stack([factor(p, theta, -1) for theta in PHASE])
    result = np.broadcast_to(np.eye(5), d.shape).copy()
    for q, r in enumerate(pairs):
        if q < r and p not in (q, r):
            c = factor(q, pi, 1)
            result = (d @ c @ adj(d) @ adj(c)) @ result
    assert np.max(abs(result[:, 3:, 3:] - np.eye(2))) < 1e-13
    assert np.max(abs(result[:, :3, :3].imag)) < 1e-13
    return result[:, :3, :3].real


def gates(team):
    # An outgoing crossing carries the word, an incoming one its inverse.
    arms = []
    for (a, b), side in zip(t.EDGES, t.angle_settings(), strict=True):
        pick = (a % 2) ^ team
        local = word(side[pick])
        arms.append(adj(local) if pick else local)
    return np.array(arms)


def products(team):
    arms = gates(team)
    V = [np.broadcast_to(np.eye(3), arms[0].shape)]
    for e, (i, j) in zip(arms, t.EDGES, strict=True):
        assert j == len(V)
        V.append(e @ V[i])
    return np.stack(V)


def contrast(team):
    # Circular preparation, signed filter with fair randomization on zero.
    h = charts.booked_generators()[:, :3, :3]
    det = h - h[list(charts._opposites())]
    v = products(team)
    rel = v[None, :] @ adj(v[:, None])
    rho = rel[:, :, :, None] @ h @ adj(rel[:, :, :, None])
    s = np.einsum("abzmij,mji->abz", rho, det).real / 12
    np.testing.assert_allclose(s, rel.trace(axis1=-1, axis2=-2) / 3, atol=1e-12, rtol=0)
    return s


# Two disjoint sets selected for conditioning on the calibration table.
SETTINGS = ((42, 48, 57, 66, 19, 110), (30, 53, 76, 79, 104, 64))


def marked(team, full=False):
    """Free evolution with a local pulse and its inverse at the chosen end.

    Return the signed means for the actual experiment. Never condition
    this channel on where the visitor arrived.
    """
    _, _, start, seats = w.apparatus()
    slots = (seats == 1) / sqrt(20)
    entry = start @ np.ones(20) / sqrt(20)
    gates0 = t.native()
    if not full:
        assert np.allclose(slots[:, 6], entry)
        entry = slots.T @ entry
        for g in gates0:
            assert np.linalg.norm(g @ slots - slots @ (slots.T @ g @ slots)) < 1e-13
        gates0 = [slots.T @ g @ slots for g in gates0]
    # In the permutation-symmetric comparison the neutral vector at each
    # possible visitor site is invariant. The full run uses all 140 rows.
    n = len(entry)
    a = np.broadcast_to(entry[:, None, None] * np.eye(3), (2 * D, n, 3, 3)).astype(
        complex
    )
    ports = t.angle_settings()
    masks = [seats[:, j] == 1 if full else np.arange(7) == j for j in range(7)]
    layers = w.apparatus()[0]["layers"]
    controls = []
    for layer in layers:
        tags = []
        for i, j in layer:
            e = (i - 1, (j or 7) - 1)
            index = t.EDGES.index(e)
            pick = (e[0] % 2) ^ team
            tags.append((masks[e[pick]], word(ports[index][pick])))
        controls.append(tags)

    def spin_score(mat):
        h = charts.booked_generators()[:, :3, :3]
        det = h - h[list(charts._opposites())]
        # Sum all terminal outcomes for one common filter and sharp sign.
        z = np.einsum("twij,twkl->tijkl", mat, mat.conj(), optimize=True)
        return np.einsum("tijkl,mjl,mki->t", z, h, det, optimize=True).real / 12

    readings = {}
    for pos in range(69):
        k = pos % 3
        for mask, v in controls[k]:
            a[:, mask] = v[:, None] @ a[:, mask]
        a = (gates0[k] @ a.reshape(2 * D, n, 9)).reshape(a.shape)
        for mask, v in controls[k]:
            a[:, mask] = adj(v)[:, None] @ a[:, mask]
        if pos + 1 in (1, 2, 3, 57, 60, 63, 66, 69):
            readings[pos + 1] = spin_score(a)
    return readings


def calibration():
    """Terminal pairs on conditioned copies. Retain all join frequencies."""
    _, _, start, seats = w.apparatus()
    launch = start @ np.ones(20) / sqrt(20)
    u = t.native_period()
    x = np.linalg.matrix_power(u, 19) @ launch
    a = (seats == 1) * x[:, None]
    late = np.linalg.matrix_power(u, 4) @ a
    # Joint probability indexed by early site then late site.
    p = abs(late.T) ** 2 @ (seats == 1)
    assert p.min() > 0.0002 and abs(p.sum() - 1) < 1e-12
    return p


def sample(mounted=False):
    source, clock = cell_clock.raw(mounted)
    panels = []
    joint = calibration()
    for team, home in enumerate(w.HOMES):
        rng = np.random.default_rng(76105 + team)
        responses = contrast(team)
        live = marked(team)
        indices = list(SETTINGS[team])

        def draw(n, s, rng=rng):
            assert np.max(abs(s)) < 1 + 1e-11
            return np.asarray(rng.binomial(n, np.clip((1 + s) / 2, 0, 1))).tolist()

        def range_count(s, draw=draw):
            # Pick a frequency with probability proportional to the
            # absolute second-derivative weight. Multiply the observed
            # bit by the opposite sign of that weight.
            return draw(N, -s @ weights() / D**2)

        true = clock[team][2]
        moving = {}
        for tag, visit in true.items():
            if 19 <= visit <= 23:
                moving[tag] = {
                    "pulses": draw(N_FINE, live[3 * visit][indices]),
                    "range": range_count(live[3 * visit]),
                }
        # Independent settings, conditioned only in the calibration.
        measured = draw(N_FINE, responses[6][:, indices].T)
        panels.append(
            {
                "observer": source["holders"][home],
                "anchors": ANCHORS[team],
                "pulse_indices": indices,
                "range_counts": [range_count(responses[i, j]) for i, j in PAIRS],
                "standards": measured,
                "first_writes": [range_count(live[j]) for j in (1, 2, 3)],
                "unknown": moving,
            }
        )
    return {
        "source": source,
        "range_trials": N,
        "amplitude_trials": N_FINE,
        "degree": D,
        "pairs": PAIRS,
        "scope": "Simulated follow-ups. The joint table describes conditioning in the calibration. On fresh moving copies each response pools all final holders with no earlier measurement. The two teams receive different scalar settings. Detector pulses, matched operation and terminal filter are supplied.",
        "calibration_joint": np.round(joint, 14).tolist(),
        "panels": panels,
    }


if __name__ == "__main__":
    import sys

    print(json.dumps(sample("--mounted" in sys.argv), indent=1, allow_nan=False))
