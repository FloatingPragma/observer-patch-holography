"""Two signals distinguished by paired signs, with the fifth joint response."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import product

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import aligned, all_sources, depth, destinations, ends, four_sources
from . import meeting_source as source
from .registration import HERE, digest

RECEIPT = HERE / "meetings.json"


def letters(width):
    return np.asarray(list(product([1, -1], repeat=width)), dtype=np.int64)


BITS = letters(5)
INPUTS = ((0, 2), (0, 4), (2, 4))
OUT = (1, 3)
FOUR = (*INPUTS, (5, 6))


def read():
    archive = source.read()
    rec = json.loads(RECEIPT.read_bytes())
    assert digest(source.FILE) == rec["source_sha256"]
    for k in ("run", "release", "manifest_sha256"):
        assert archive[k] == rec[k]
    return archive, rec


def basis(bank):
    u, v, w = bank
    dirs = np.array([u + v - 2 * w, u - v, u + v + w])
    return dirs / np.linalg.norm(dirs, axis=1)[:, None]


def locate(site, pairs, refs):
    # Four references of type zero. Differences of squares cancel the
    # normal contribution even if the probe is on the other layer.
    def rsq(raw):
        return np.minimum.reduce(
            [
                ((raw[:, None] - v[None]) ** 2).sum(axis=-1).mean(axis=-1)
                for v in (refs, refs[:, ::-1])
            ]
        )

    cal = rsq(refs)
    step2 = cal[0, 1:]
    gram = (step2[:, None] + step2 - cal[1:, 1:]) / 2
    np.testing.assert_allclose(gram, np.diag(step2), rtol=0, atol=1e-10)
    d = rsq(site[pairs])
    return (d[:, :1] - d[:, 1:] + step2) / (2 * np.sqrt(step2))


def prepare(archive):
    src, d, r = destinations.read()
    board = aligned.patch(d)
    names = board[0]
    a, b, *_ = ends.calibration()
    x = destinations.chart(board, src["receiver_offset"], a, False)
    y = destinations.chart(board, depth.SECOND, b, True)
    ref = json.loads((HERE / "destinations.json").read_bytes())["grid"]["stations"]
    ref_ids = np.searchsorted(names, [r["reports"][i][1] for i in ref])
    teams = archive["teams"]
    pairs = [np.searchsorted(names, np.array(q)[:, 1:]) for q in teams]
    # A held-out comparison. Origins, inter-reference steps and
    # orientations are matched before reading the electric or colour data.
    centres = []
    for ids in pairs:
        c = locate(x, ids, x[ref_ids])
        c2 = locate(y, ids, y[ref_ids])
        np.testing.assert_allclose(c, c2, rtol=0, atol=1e-10)
        centres.append(c)
    # Translate the registered partner assignment into each holder's
    # local port. Only the ordered step vectors go to the predictor.
    active = {}
    for link in archive["links"]:
        for k in link:
            row = archive["facts"][archive["names"].index(k)]
            active[k] = next(p[0] for p in row[-1] if p[1] in link)
    orientations = []
    for ids, team, site, bank, ports, reverse in zip(
        pairs, teams, (x, y), (a, b), (ends.EVEN, ends.ODD), (False, True), strict=True
    ):
        vec = bank @ basis(bank).T * (-1 if reverse else 1)
        indices = np.array(
            [[ports.index(active[i]), ports.index(active[j])] for _, i, j in team]
        )
        transverse = site[ids, 1] * (-1 if reverse else 1)
        order = np.argsort(transverse, axis=1)
        assert (abs(transverse[:, 0] - transverse[:, 1]) > 1).all()
        orientations.append(vec[np.take_along_axis(indices, order, axis=1)])
    return centres, orientations


def predict(start, stop, directions):
    # No peer identifiers or measured colour changes. Positions are
    # relative to the same four reference pairs. Retain normal height
    # separately. Different transverse steps can preserve axial
    # alignment and change the half separation.
    left, right = directions.transpose(1, 0, 2)
    aligned_move = abs(left[:, 0] - right[:, 0]) < 1e-8
    delta = np.column_stack(
        [(left[:, :2] + right[:, :2]) / 2, (right[:, 1] - left[:, 1]) / 2]
    )
    residual = np.linalg.norm(start[:, None] + delta[:, None] - stop[None], axis=2)
    hit = aligned_move[:, None] & (residual < 1e-8)
    return (
        hit,
        delta,
        float(residual[hit].max()),
        float(residual[aligned_move[:, None] & ~hit].min()),
    )


def colour_classes(observed):
    words = BITS[:16, 1:]
    result = []
    for pattern in observed["classes"]:
        counts = np.array(pattern["counts"])
        den = counts.sum(axis=(1, 2, 3))
        x = np.array([1, -1])
        scale = x[:, None] * x[None, :]
        # Conditional counts for both choices of both message signs.
        for part in (words[:, :2], words[:, 2:]):
            assert not (counts @ part).any()
        a, b = (words[:, 0] * words[:, 1], words[:, 2] * words[:, 3])
        one = counts @ a
        two = counts @ b
        assert not ((one * scale).sum(axis=(1, 2))).any()
        assert not ((two * scale).sum(axis=(1, 2))).any()
        forward = (two * x[None, :, None]).sum(axis=(1, 2))
        reverse = (one * x[None, None, :]).sum(axis=(1, 2))
        assert np.array_equal(forward, reverse)
        result.append(
            [str(F(int(v), int(k))) for v, k in zip(forward, den, strict=True)]
        )
    return result


def arms(archive, observed):
    centres, orientation = prepare(archive)
    s, t = centres
    forecast, v, err, gap = predict(s, t, orientation[0])
    backward, _, err2, gap2 = predict(t, s, orientation[1])
    assert np.array_equal(forecast, backward.T)
    squared = ((s[:, None] - t[None]) ** 2).sum(axis=2) + ends.HEIGHT**2
    unit = abs(squared - 1) < 1e-8
    signals = colour_classes(observed)
    assert {tuple(q) for q in signals} == {("0", "0", "0"), ("0", "1/4", "1")}
    measured = np.array(
        [signals[k][1] == "1/4" for k in observed["pattern_index"]]
    ).reshape(unit.shape)
    assert np.array_equal(forecast, measured)
    assert np.all(unit[measured])
    samples = []
    for i, j in np.argwhere(measured):
        before = archive["teams"][0][i]
        after = archive["teams"][1][j]
        move = v[i] / [destinations.AXIAL, aligned.B, aligned.B]
        labels = np.rint(move + [2 / 3, 0, 0]).astype(int).tolist()
        samples.append([before[0], after[0], *labels])
    hit_steps = v[measured.any(axis=1)]
    assert np.linalg.matrix_rank(hit_steps - hit_steps[0], tol=1e-9) == 3
    # Same X,Y at one receiver. Its Z can be different.
    tests = []
    for i, j in np.argwhere(measured):
        for k in np.flatnonzero(np.linalg.norm(t[:, :2] - t[j, :2], axis=1) < 1e-8):
            if j != k:
                assert not measured[i, k]
                tests.append(
                    [
                        archive["teams"][0][i],
                        archive["teams"][1][j],
                        archive["teams"][1][k],
                        float(squared[i, j]),
                        float(squared[i, k]),
                    ]
                )
    blind = Counter(
        (int(np.rint(c[0] / destinations.AXIAL)), int(np.rint(c[1] / aligned.B)))
        for c in s
    )
    return {
        "pairs": list(measured.shape),
        "unit": int(unit.sum()),
        "responses": samples,
        "directions": [
            [*k, n] for k, n in sorted(Counter(tuple(q[2:]) for q in samples).items())
        ],
        "nearest_wrong": min(gap, gap2),
        "worst_match": max(err, err2),
        "same_centre": tests,
        "distinct_launch_centres": len(blind),
        "signals_by_class": signals,
    }


def bridge_trial(active, word, path, pairs):
    ordered = sorted((active[path[i]][path[j]][2], k) for k, (i, j) in enumerate(pairs))
    edges = [(path[pairs[k][0]], path[pairs[k][1]]) for _, k in ordered]
    start = dict(zip(path, word, strict=True))
    # Colour charge +1 at each site. Pay the entire exterior at the
    # last site in the list. An oriented link can point into a leaf.
    width = len(path)
    field = [1, 4, 3, 2] if width == 5 else [3, 4, -1, 6, -1, 1]
    sector = Sector(edges, start, field)
    assert {v: e for v, e in zip(sector.owners, sector.exterior, strict=True) if e} == {
        path[-1]: width
    }
    assert len(set(sector.fluxes)) == 1
    # Order words by the local letters.
    code = np.array(sector.words)[:, [sector.owners.index(a) for a in path]]
    return (
        sector,
        (code - 1) @ (1 << np.arange(width)[::-1]),
        [tuple(ordered[j][1] for j in group) for group in sector.layers],
    )


def unitary_check(archive, guide, path):
    peers = source.inspect(archive)
    # Sorting the paired disjoint contacts has no effect.
    structure = [sorted(g) for g in guide["layers"]]
    worst = 0.0
    width = len(path)
    tested = []
    for k in range(width + 1):
        ref, ix, visits = bridge_trial(
            peers, [2] * k + [1] * (width - k), path, guide["edges"]
        )
        assert [sorted(x) for x in visits] == structure
        tested.extend(ix.tolist())
        steps = [expm(-1j * ref._generator(layer)) for layer in ref.layers]
        evolution = np.eye(len(ix))
        measured = np.eye(len(ix))
        for n, row in enumerate(guide["trials"]):
            if n:
                gate = steps[(n - 1) % len(steps)]
                evolution = gate @ evolution
                measured = (abs(gate) ** 2) @ measured
            for tag, power, actual in (
                ("terminal", 2, abs(evolution) ** 2),
                ("monitored", 1, measured),
            ):
                target = np.array(row[tag])[np.ix_(ix, ix)] / row["unit"] ** power
                assert np.all(target.sum(axis=1) == 1)
                worst = max(worst, float(abs(actual.T - target).max()))
    assert sorted(tested) == list(range(2**width))
    assert worst < 1e-12
    return worst


def ratios(a, b):
    return [str(F(int(q), int(b))) for q in a]


def contrasts(weight, den):
    bits = letters(len(weight).bit_length() - 1)
    inputs = INPUTS if len(weight) == 32 else FOUR
    a = np.column_stack([bits[:, i] * bits[:, j] for i, j in inputs])
    q = bits[:, OUT[0]] * bits[:, OUT[1]]
    y = weight @ q
    scale = len(bits) * den
    assert y.sum() == 0
    # No individual terminal site carries either parity even when
    # the two signs at launch are specified simultaneously.
    conditional = []
    for v in a.T:
        signals = []
        for p, r in product((1, -1), repeat=2):
            which = (v == p) & (q == r)
            assert which.sum() == len(bits) // 4
            assert not (weight[which].sum(axis=0) @ bits).any()
            signals.append(y[which].sum())
        conditional.append(ratios(signals, scale // 4))
    return {
        "from_sender": ratios(a.T @ y, scale),
        "own": str(F(int(q @ y), scale)),
        "joint": ratios((a * q[:, None]).T @ y, scale),
        "given_both": conditional,
    }


def connected(archive, guide, path):
    error = unitary_check(archive, guide, path)
    readings = []
    for row in guide["trials"]:
        div = row["unit"]
        readings.append(
            {
                "uninterrupted": contrasts(np.array(row["terminal"]), div**2),
                "each_visit": contrasts(np.array(row["monitored"]), div),
            }
        )
    result = {"max_probability_error": error, "by_count": readings}
    if len(path) == 7:
        return result
    first = readings[1]["uninterrupted"]["from_sender"]
    second = readings[2]["uninterrupted"]["from_sender"]
    forecast = []
    for x, y in zip(first, second, strict=True):
        r, s = F(x), F(y)
        forecast.append(str((2 * s - 5 * r) / 16))
    assert forecast == readings[5]["uninterrupted"]["joint"]
    return {
        **result,
        "predicted_joint_at_five": forecast,
    }


def run():
    archive, r = read()
    fork = connected(archive, r["fork"], source.FORK)
    return {
        "manifest_sha256": archive["manifest_sha256"],
        "collider_sha256": digest(RECEIPT),
        "links": arms(archive, r["links"]),
        "connected": connected(archive, r["guide"], source.PATH),
        "fork": fork,
        "positions": four_sources.reconstruct(archive, fork),
        "all_sources": all_sources.run(archive, r["fork"]),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
