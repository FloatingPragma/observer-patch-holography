"""Two separately placed tags on the Level 2 guide. Compare matched terminal records."""

import json
from itertools import pairwise, permutations

import numpy as np

from ...dynamics import Sector
from . import flight, registration, survey
from .registration import GUIDE

PAIRS = list(permutations(range(5), 2))
LAUNCH = (0, 4)
STOP = 19
ARMS = (((0, 2), (1, 4)), ((0, 4), (1, 2)))
# The first entry is the colour, the second the weak lower.
PORTS = np.array(flight.guide()["mouths"])


def apparatus(pair, colour):
    labels = dict.fromkeys(GUIDE, 0)
    labels[GUIDE[pair[0]]] = colour
    labels[GUIDE[pair[1]]] = 5
    charge = np.array([0, 1, 1, 1, 0, -3])
    first = np.cumsum(charge[list(labels.values())])[:-1]
    ix = np.argsort(flight.guide()["priorities"])
    edges = [(GUIDE[k], GUIDE[k + 1]) for k in ix]
    s = Sector(edges, labels, first[ix])
    assert dict(zip(s.owners, s.exterior, strict=True)) == {
        x: -2 * int(x == 153) for x in GUIDE
    }
    ids = [
        (GUIDE.index(s.owners[w.index(colour)]), GUIDE.index(s.owners[w.index(5)]))
        for w in s.words
    ]
    order = [ids.index(x) for x in PAIRS]
    cuts = np.array(s.fluxes)[order][:, np.argsort(ix)]
    return s, order, cuts


def indicator(field):
    """Read just those links that separate the tags, including polarity."""
    return (field == 1).astype(int) - (field == -3).astype(int)


def polarizer(projectors, sign):
    # Select the settings for every possible cut string before release.
    # No fitted coordinate, distance or assignment of positions enters.
    j = projectors - projectors.conj()
    op = sum(t * (j[p] - j[q]) / 2 for t, (p, q) in zip(sign, PORTS, strict=True))
    eig, vec = np.linalg.eigh(op)
    assert eig[2] > 0 and abs(eig[0] + eig[2]) + abs(eig[1]) < 1e-12
    return np.outer(vec[:, 2], vec[:, 2].conj())


def release():
    p = flight.spectrum()
    part = []
    for colour in (1, 2, 3):
        s, order, cuts = apparatus(LAUNCH, colour)
        part.append(s.evolve(STOP)[order])
    amp = np.stack(part, axis=1)
    np.testing.assert_allclose(
        amp[:, 1:], np.repeat(amp[:, :1], 2, axis=1), atol=1e-13, rtol=0
    )
    trials = []
    for pair, fields, y in zip(PAIRS, cuts, amp, strict=True):
        # Compatibility of cut and colour readings permits sorting by
        # the four reported fields after each trial. Include the misses.
        ray = polarizer(p, indicator(fields))
        trials.append(
            {
                "presence": [GUIDE[i] for i in pair],
                "electric": [[int(e), -int(e)] for e in fields],
                "joint": flight.analyse(p, ray, y),
                "normal": flight.analyse(p, flight.normal_launch(p), y),
            }
        )
    return trials


def response(outcome, key):
    r = outcome[key]
    field = np.array(outcome["electric"])
    assert np.array_equal(field[:, 0], -field[:, 1])
    signs = indicator(field[:, 0])
    readings = np.subtract(r["plus"], r["minus"]) / r["arrival"]
    return float(signs @ (readings[PORTS[:, 0]] - readings[PORTS[:, 1]]) / 2)


def gram(d, i, ids):
    v = d[i, ids] ** 2
    return (v[:, None] + v[None, :] - d[np.ix_(ids, ids)] ** 2) / 2


def positions(rows):
    d = np.zeros((5, 5))
    for row in rows:
        i, j = [GUIDE.index(m) for m in row["presence"]]
        d[i, j] = response(row, "joint")
    np.testing.assert_allclose(d, d.T, rtol=0, atol=5e-11)
    # Ranges alone. Use the first tetrahedron for the axes. The last
    # diagonal of g must equal the fifth position's reconstructed norm squared.
    g = gram(d, 0, [1, 2, 3, 4])
    u = np.linalg.cholesky(g[:3, :3])
    x = np.vstack([np.zeros(3), u, np.linalg.solve(u, g[:3, 3])])
    np.testing.assert_allclose(survey.ranges(x), d, atol=1e-10, rtol=0)
    return d, x


def read_cuts(row, links):
    # Both cumulative indicators decoded independently. The exterior
    # is fixed. No holder presence outcomes enter the computation.
    f = np.array(row["electric"])[:, 0]
    left = np.stack([np.isin(f, [1, -2]), np.isin(f, [-3, -2])])
    return (~left).astype(float) @ links


def compare(rows):
    data = survey.read()
    d, x = positions(rows)
    a = survey.recover(data, 152)[0]
    b, steps, *_ = survey.recover(data, 153)
    r = survey.exchange(data, 152, 153)
    shift = b[0]
    # No two-body outcome enters this exchange or the single anchor.
    np.testing.assert_allclose(r @ r.T, np.eye(3), atol=1e-12, rtol=0)
    dev = []
    velocities = []
    normal = survey.normal_response(data)
    for row in rows:
        i, j = [GUIDE.index(m) for m in row["presence"]]
        actual = a[[i, j]]
        decoded = read_cuts(row, steps) + shift
        vel = (actual - a[list(LAUNCH)]) / STOP
        vb = (decoded - b[list(LAUNCH)]) / STOP
        witness = response(row, "normal")
        expect = np.array([int(i <= k) - int(j <= k) for k in range(4)]) @ normal
        dev.append(
            [
                np.linalg.norm(actual @ r + shift - decoded),
                np.linalg.norm(vel @ r - vb),
                abs(d[i, j] - np.linalg.norm(actual[1] - actual[0])),
                abs(witness - expect),
            ]
        )
        velocities.append(
            {"pair": [i, j], "in_152": vel.tolist(), "in_153": vb.tolist()}
        )
    assert np.max(dev) < 1e-10
    events = [(i, 4) for i in (1, 2, 3)] + [(0, j) for j in (1, 2, 3)]
    joint = np.array([(x[[i, j]] - x[list(LAUNCH)]).flatten() for i, j in events])
    return {
        "ordered_ranges": d.tolist(),
        "tetrahedron_gram_spectra": [
            np.linalg.eigvalsh(gram(d, i, [1, 2, 3])).tolist() for i in LAUNCH
        ],
        "min_probability": min(row["joint"]["arrival"] for row in rows),
        "six_displacements_abs_det": float(abs(np.linalg.det(joint))),
        "max_error_position_velocity_range_normal": np.max(dev, axis=0).tolist(),
        "frame_rotation": r.tolist(),
        "frame_translation": shift.tolist(),
        "means_per_write": velocities,
    }


def gate(left):
    # Independent isolation at DE, including the electric shift.
    s = Sector([(290, 153)], {290: left, 153: 5}, [1])
    assert s.fluxes[1][0] == (-2 if left == 0 else -3)
    return float(abs(s.evolve(1)[1]) ** 2)


def controls(d):
    # Infer the contacts with the calibrated upper bound on one jump
    # and connectivity. The visit priorities are supplied separately.
    edges = [(i, j) for i in range(5) for j in range(i + 1, 5) if d[i, j] < 1.001]
    assert edges == list(pairwise(range(5)))
    assert np.argsort(flight.guide()["priorities"]).tolist() == [3, 2, 1, 0]
    eta, beta = gate(0), gate(1)
    forecast = [eta**2 * beta / 2, (1 - eta) * beta / 2]
    results = []
    for pairs, expected in zip(ARMS, forecast, strict=True):
        seen = []
        for pair in pairs:
            s, order, cuts = apparatus(pair, 1)
            p = abs(s.evolve(3)[order]) ** 2
            seen.append(float(p[cuts[:, 1] == -3].sum()))
        assert abs(np.mean(seen) - expected) < 1e-12
        results.append(
            {
                "pairs": [list(pair) for pair in pairs],
                "mean_squared_range": float(np.mean([d[pair] ** 2 for pair in pairs])),
                "individual_minus_three": seen,
                "forecast": expected,
                "observed": float(np.mean(seen)),
            }
        )
    return {
        "inferred_edges": [list(edge) for edge in edges],
        "lower_vacancy": eta,
        "lower_colour": beta,
        "mixtures": results,
    }


def run():
    source = registration.source(2)[0]
    rows = release()
    comparison = compare(rows)
    return {
        "source": source,
        "guide": flight.guide(),
        "preparation": "Colour at 152, lower at 153. Two fixed colours supply 158, which feeds 153.",
        "local_records": STOP,
        "terminal": rows,
        "comparison": comparison,
        "controls": controls(np.array(comparison["ordered_ranges"])),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
