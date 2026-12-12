"""Local light-mode area by electric histories and independent corner draws."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
import json
from math import comb
from pathlib import Path
from unittest.mock import patch

from ..operational_endpoint import read as pulse
from ..quantum_words import survey
from . import precision

HERE = Path(__file__).resolve().parent
PORTS = HERE / "ports.json"
DEPTH = 12
SOURCES = (0, 2)
WINDOWS = (1, 2, 4, 8, 16, 32, 64)


def corners(rows, column):
    """Walk the inverse face permutation and cross both ways at omitted joins."""
    edge, s = min(column.items())
    u, v = edge[::s]
    todo = [(u, next(k for k, r in enumerate(rows[u]) if r[0] == v))]
    slots = set()
    while todo:
        u, i = todo.pop()
        if (u, i) in slots:
            continue
        slots.add((u, i))
        v, k, status = rows[u][i]
        assert rows[v][k] == [u, i, status]
        if status == 3:
            todo.append((v, k))
        v, k, _ = rows[u][(i - 1) % 3]
        todo.append((v, k))
    return slots


def kernel(rows, cols, counts, depth, distinct=False):
    """Count equally likely slot choices. Retain multiplicities at joined gateways."""
    owners = defaultdict(list)
    on_face = []
    used = set()
    for j, col in enumerate(cols):
        slots = corners(rows, col)
        assert len(slots) == counts[j] and slots.isdisjoint(used)
        used.update(slots)
        on_face.append([u for u, _ in slots])
        for u, _ in slots:
            owners[u].append(j)
    out = []
    for i, row in enumerate(on_face):
        if distinct:
            row = set(row)
        hist = Counter(j for u in row for j in owners[u])
        hist[i] += 3 * len(row)
        assert sum(hist.values()) <= 6 * len(row)
        assert depth[i] == DEPTH or sum(hist.values()) == 6 * len(row)
        out.append({j: F(v, 6 * len(row)) for j, v in hist.items()})
    return out


def returns(kernel, i, last):
    """Probability to be back, omitting trajectories once they leave the aperture."""
    dist = {i: F(1)}
    yield dist[i]
    for _ in range(last):
        nxt = defaultdict(F)
        for u, a in dist.items():
            for v, b in kernel[u].items():
                nxt[v] += a * b
        dist = nxt
        yield dist[i]


def electric_moments(signal, area):
    """Convert successive signed rim sums to diagonal return probabilities."""
    prob = [F(1)]
    for n in range(len(signal)):
        weighted = sum(comb(n, (n - t) // 2) * signal[t] for t in range(n + 1)) / 2**n
        prob.append(prob[-1] - weighted / (18 * area))
    return prob


def chebyshev(prob):
    """Diagonal moments of T_j(4R−3I), where the spectrum of R lies in [1/2,1]."""
    prev, poly = [], [1]
    out = []
    for _ in prob:
        out.append(sum(c * v for c, v in zip(poly, prob)))
        nxt = [0] * (len(poly) + 1)
        for j, c in enumerate(poly):
            nxt[j] -= 6 * c
            nxt[j + 1] += 8 * c
        for j, c in enumerate(prev):
            nxt[j] -= c
        if len(poly) == 1:
            nxt = [-3, 4]
        prev, poly = poly, nxt
    assert max(map(abs, out)) <= 1
    return out


@cache
def coefficients(n):
    """Two-sided Laurent coefficients of ((6 + z + z^-1)/8)^n, folded."""
    row = [1]
    for _ in range(n):
        new = [0] * (len(row) + 2)
        for j, c in enumerate(row):
            new[j] += c
            new[j + 1] += 6 * c
            new[j + 2] += c
        row = new
    return [F(row[j] * (1 if j == n else 2), 8**n) for j in range(n, len(row))]


def interval(m, moments, area):
    """Certified interval for area/π on every completion of this aperture."""
    a, b = coefficients(m), coefficients(2 * m)
    coeff = [2 * m * (x - y) / area for x, y in zip(a + [F(0)] * m, b, strict=True)]
    known = sum(v * w for v, w in zip(coeff, moments))
    error = sum(map(abs, coeff[len(moments) :]))
    return known - error, known + error


@cache
def regular(n):
    """Independent triangular reference using two-step honeycomb return counts."""

    def ways(k):
        return sum(comb(k, j) ** 2 * comb(2 * j, j) for j in range(k + 1))

    return sum(F(comb(n, k) * ways(k), 9**k) for k in range(n + 1)) / 2**n


def predict(prob, area):
    """Recover a signed rim history from the corner records alone."""
    out = []
    for n in range(len(prob) - 1):
        lower = sum(comb(n, (n - t) // 2) * out[t] for t in range(n))
        out.append(2**n * 18 * area * (prob[n] - prob[n + 1]) - lower)
    return out


def panel(i, cols, areas, normal, changed):
    signal = [v for (v,) in pulse.readbacks(cols, areas, {i: 1}, [i], 2 * DEPTH - 1)]
    neutral = list(returns(normal, i, 2 * DEPTH))
    assert electric_moments(signal, areas[i]) == neutral
    wrong = list(returns(changed, i, 2 * DEPTH))
    mismatch = next(j for j in range(len(wrong)) if wrong[j] != neutral[j])
    predicted = predict(neutral, areas[i])
    assert predicted == signal
    gain = (signal[0] - signal[1]) / (
        324 * areas[i] * (1 - 2 * neutral[1] + neutral[2])
    )
    assert gain == F(1, 9)
    moments = chebyshev(electric_moments(signal, areas[i]))
    estimates = {}
    for m in WINDOWS:
        lo, hi = interval(m, moments, areas[i])
        if 2 * m <= 2 * DEPTH:
            assert lo == hi == 2 * m * (neutral[m] - neutral[2 * m]) / areas[i]
        estimates[str(m)] = [str(lo), str(hi)]
    # The corner predictions determine the signed time sequence by triangularity.
    # Test cadence on four readings whose cadence is withheld from the decoder.
    cadence = {}
    for skip in (1, 2, 3):
        obs = signal[::skip][:4]
        matches = [k for k in range(1, 8) if obs == predicted[::k][:4]]
        assert matches == [skip]
        cadence[str(skip)] = matches
    assert areas[i] == 1
    return dict(
        face=i,
        corners=int(6 * areas[i]),
        electric=list(map(str, signal)),
        corner_returns=list(map(str, neutral)),
        wrong_draw_first_difference=mismatch,
        wrong_draw_return=str(wrong[mismatch]),
        cadence=cadence,
        measured_step_squared=str(gain),
        area_over_pi=estimates,
        rounded_m32_over_pi=precision.rounded_interval(signal),
    )


def measure(mounted=None):
    packed = json.loads(PORTS.read_bytes())
    rows = dict(packed)
    base = json.loads((survey.HERE / "ports.json").read_bytes())
    assert all(rows[u] == r for u, r in base["rows"])
    reached = {survey.START}
    todo = [survey.START]
    while todo:
        for v, _, status in rows[todo.pop()]:
            if status != 3 and v in rows and v not in reached:
                reached.add(v)
                todo.append(v)
    isolated = set(rows) - reached
    assert all(status == 3 for u in isolated for _, _, status in rows[u])
    with patch.object(survey, "DEPTH", DEPTH):
        if mounted:
            for run in survey.PRIOR["manifests_sha256"]:
                assert survey.acquire(mounted / run) == packed
        cols, counts, depth = survey.chart(rows.__getitem__)
    areas = [F(n, 6) for n in counts]
    normal = kernel(rows, cols, counts, depth)
    changed = kernel(rows, cols, counts, depth, distinct=True)
    return dict(
        release=survey.PRIOR["release"],
        manifests_sha256=survey.PRIOR["manifests_sha256"],
        ports_sha256=survey.digest(PORTS),
        precision_proof_pieces=precision.verify(),
        surveyed_rows=len(rows),
        isolated=len(isolated),
        faces=len(cols),
        depth=DEPTH,
        panels=[panel(i, cols, areas, normal, changed) for i in SOURCES],
        regular_area_over_pi={
            str(m): str(2 * m * (regular(m) - regular(2 * m))) for m in WINDOWS
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    receipt = measure(args.mounted)
    path = HERE / "record.json"
    if args.create:
        with path.open("x") as f:
            f.write(json.dumps(receipt, indent=2) + "\n")
    assert json.loads(path.read_text()) == receipt
    print(receipt["faces"], receipt["ports_sha256"])
