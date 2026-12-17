"""Recover positions from products of observer answers, then predict one leaf reading."""

import gzip
import hashlib
import json
from collections import Counter
from itertools import permutations
from math import sqrt

import networkx as nx
import numpy as np

from . import aligned, depth, destinations, ends, side_signs
from .registration import HERE, digest

PIN = "7f77ebf14a9d0e621a46ac3b2ca0d6b17a30c3dc0eed0b2aeef999d2d99870fe"
BEAMS = "040debf9243a144d8e8fc41515bd324359aff289269f500aae3c02c1466d8f92"
STEPS = ((0, 0), (0, 1), (1, 0), (1, 1), (2, 2))
# Relative to the other layer, these are the increments of p, y, z.
# The common height and p offset cancel after the second booking.
INC = np.array([(1, 1, 0), (1, 0, -1), (1, 0, 1), (1, -1, 0), (0, 0, 0)])
LENGTH = np.array([3, 1, 1])
HEADINGS = [
    (i, j) for i, j in permutations(range(5), 2) if (INC[i] - INC[j]) ** 2 @ LENGTH == 4
]
VELOCITY = np.array([INC[i] - INC[j] for i, j in HEADINGS])
B = aligned.B


def read():
    src, d, menu = destinations.read()
    board = aligned.patch(d)
    raw = gzip.decompress((HERE / "fringes.json.gz").read_bytes())
    assert (
        hashlib.sha256(raw).hexdigest() == PIN and digest(HERE / "beams.json") == BEAMS
    )
    reports = json.loads(raw)
    trials = json.loads((HERE / "beams.json").read_bytes())
    assert (
        reports["manifest_sha256"]
        == src["manifest_sha256"]
        == trials["manifest_sha256"]
    )
    assert reports["route_sha256"] == destinations.PIN
    assert trials["input_sha256"] == side_signs.read()["input_sha256"] == PIN
    stops = np.repeat(np.arange(len(menu["sizes"])), menu["sizes"])
    even = np.flatnonzero(stops % 2 == 0)
    return src, board, reports, trials, even


def chart(site, ids):
    samples = site[ids]
    assert np.isfinite(samples).all()
    assert abs(np.diff(samples[:, :, [0, 2]], axis=1)).max() < 1e-10
    return np.column_stack(
        [samples.mean(axis=1), abs(np.diff(samples[:, :, 1], axis=1)) / 2]
    )


def locate(src, board, reports, even):
    names, p, t, h, _ = board
    a, b = ends.calibration()[:2]
    pilot = destinations.chart(board, src["receiver_offset"], a, False)
    check = destinations.chart(board, depth.SECOND, b, True)
    # These locations were inferred from independent local records, with
    # opposite choices of X and Y. No itinerary goes to either reader.
    ix, iy = [
        np.searchsorted(names, team["identified"])
        for team in reports["local"]["traces"]
    ]
    for ids, r in zip([ix, iy], reports["local"]["traces"], strict=True):
        assert np.array_equal(names[ids], r["identified"]) and len(ids) == len(even)
        assert (
            not h[ids].any() and (t[ids[:, 0]] < 0).all() and (t[ids[:, 1]] > 0).all()
        )
    assert np.array_equal(ix, iy)
    # The pilot team uses ranges to four references from the calibrated
    # contacts. Only differences of squares enter the location estimate.
    meta = json.loads((HERE / "destinations.json").read_bytes())["grid"]
    ref = np.searchsorted(even, meta["stations"])
    refs = pilot[ix[ref]]
    squares = ((pilot[ix][:, None] - refs[None]) ** 2).sum(axis=-1).mean(axis=-1)
    pitch = squares[ref[0], 1:]
    gram = (pitch[:, None] + pitch - squares[ref[1:], 1:]) / 2
    np.testing.assert_allclose(gram, B**2 * np.diag([12, 4, 4]), rtol=0, atol=1e-10)
    x = (squares[:, :1] - squares[:, 1:]) / (2 * np.sqrt(pitch)) + np.sqrt(pitch) / 2
    # The second team has different pilot settings and origin. Its two
    # centres reverse on changing outward conventions. Extent is even.
    y = chart(check, iy)
    back = (y - y[0])[:, [0, 1, 3]] * [-1, -1, 1]
    error = np.linalg.norm(x - back, axis=1)
    assert max(error) < 1e-10
    xyz = x / [sqrt(3) * B, B, B]
    units = np.rint(xyz).astype(int)
    np.testing.assert_allclose(xyz, units, atol=1e-10, rtol=0)
    assert len(np.unique(units, axis=0)) == len(ix)
    assert np.array_equal(p[ix[:, 0]] - p[ix[0, 0]], units[:, 0])
    ids = np.asarray(meta["reports"])
    box = units[np.searchsorted(even, ids)].reshape(7, 8, 7, 3)
    expected = np.moveaxis(np.indices((7, 8, 7)), 0, -1) * 2 + [-2, -10, -10]
    np.testing.assert_array_equal(box, expected)
    return ix, units, float(max(error)), pilot, check


def counts(ix, units):
    graph = nx.Graph()
    graph.add_edges_from(ix.tolist())
    n = nx.number_connected_components(graph)
    rank = len(graph) - n

    def duplicates(values):
        return sum(n * (n - 1) for n in Counter(values).values())

    hits = len(ix)
    common = duplicates(ix.flat)
    centres = duplicates(map(tuple, units[:, :2]))
    # Same centre, different extent cannot share one leg.
    assert len(set(map(tuple, ix))) == hits
    return {
        "placements": hits,
        "holders": len(graph),
        "components": n,
        "independent_products": rank,
        "cycle_constraints": hits - rank,
        "one_in_common": common,
        "neither": hits**2 - common - hits,
        "equal_centre_distinct": centres,
    }


def availability(board, idx, even):
    # Only the registered contacts in the bounded survey enter this count.
    # A failure can be truncation at its boundary. Check the two selected
    # origins away from the boundary separately.
    _, p, t, _, links = board
    here = np.broadcast_to(idx[:, None, :], (len(idx), len(HEADINGS), 2)).copy()
    summary = []
    for n in range(1, 5):
        for half in range(2):
            op = np.array([STEPS[order[half]] for order in HEADINGS])
            after = np.where(here >= 0, links[here, op], -1)
            four = np.sort(np.concatenate([here, after], axis=2))
            allowed = (four[:, :, 0] >= 0) & (np.diff(four, axis=2) > 0).all(axis=2)
            here = np.where(allowed[:, :, None], after, -1)
        all_twelve = np.flatnonzero(allowed.all(axis=1))
        selected = even[all_twelve].tolist() if n >= 3 else []
        summary.append([n, int(allowed.sum()), len(all_twelve), selected])
        if n == 3:
            for q in idx[all_twelve]:
                assert max(abs(p[q]).max(), abs(t[q]).max()) + 8 < 64
    return summary


def ranges(board, even, x, raw, pilot, check):
    names, _, _, _, _ = board
    ind = np.searchsorted(even, raw["origin"])
    start = x[ind]
    # Use just the first local two-write displacements and ask where
    # each repetition leads. Subsequent records test these predictions.
    first_ids = np.searchsorted(names, np.array([route[2] for route in raw["paths"]]))
    start_ids = np.searchsorted(names, raw["paths"][0][0])
    shifts = chart(pilot, first_ids) - chart(pilot, start_ids[None])
    v = shifts[:, [0, 1, 3]] / [sqrt(3) * B, B, B]
    np.testing.assert_allclose(v, VELOCITY, atol=1e-10, rtol=0)
    np.testing.assert_allclose((shifts**2).sum(axis=1), 4 * B**2, rtol=0, atol=1e-10)
    rows = []
    drift = 0.0
    for result in raw["checks"]:
        w = result["stop"]
        ids = np.searchsorted(names, np.array([route[w] for route in raw["paths"]]))
        second = chart(check, ids) - chart(check, start_ids[None])
        drift = max(
            drift, float(np.max(abs(shifts / 2 - second * [-1, -1, -1, 1] / w)))
        )
        expected = start + (w // 2) * VELOCITY
        # Target programmes are selected independently of the actual path.
        tuned = x[np.searchsorted(even, result["settings"])]
        assert np.array_equal(expected, tuned)
        r = expected[:, None] - tuned[None]
        common = (r[:, :, 0] == 0).astype(int) * (
            (r[:, :, 1] == r[:, :, 2]).astype(int)
            + (r[:, :, 1] == -r[:, :, 2]).astype(int)
        )
        response = np.array(result["leaf_quarters"])
        # A single arm gives 1/4 for either sign. With both arms the
        # monitored and uninterrupted probabilities differ.
        prediction = np.array([[0, 0, 0, 0], [1, 1, 1, 1], [4, 0, 2, 2]])[common]
        assert np.array_equal(prediction, response)
        dist = r**2 @ LENGTH
        assert np.array_equal(dist == 0, response[:, :, 0] != response[:, :, 1])
        assert dist[0, 2] == dist[0, 3] and common[0, 2] == 1 and common[0, 3] == 0
        rows.append([w, *np.bincount(common.ravel(), minlength=3).tolist()])
    assert drift < 1e-10
    return {
        "origin": raw["origin"],
        "origin_shift": start.tolist(),
        "max_velocity_disagreement": drift,
        "none_one_both": rows,
        "four_repeats": sum(len(v) == 9 for v in raw["paths"]),
    }


def run():
    src, board, report, beams, even = read()
    ix, x, err, pilot, check = locate(src, board, report, even)
    limits = availability(board, ix, even)
    assert limits[2][-1] == [r["origin"] for r in beams["runs"]]
    return {
        "manifest_sha256": src["manifest_sha256"],
        "collider_unpacked": PIN,
        "beams_sha256": BEAMS,
        "placement_disagreement": err,
        "domain": counts(ix, x),
        "word_census": limits,
        "increment_by_two": VELOCITY.tolist(),
        "origins": [ranges(board, even, x, row, pilot, check) for row in beams["runs"]],
        "sides": side_signs.run(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
