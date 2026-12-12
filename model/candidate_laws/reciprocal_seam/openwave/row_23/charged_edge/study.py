"""Compare the lowest work reports of two probes on a three-opening release."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import repair_terms, swap_term
from ...row_04.equal_visit import acquire
from ...row_13.released_field.complete_sphere import Meter

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "price_spectrum/records.json"
PIN = "2793829c75ecd0820c890a5cfc40a6f33b79c1c81065deef7eb9cc6fa4aecff0"
SEAMS = ((1, 3), (10, 11), (25, 66))
BASE = 56
UNIT = 10**10
BITS = tuple(product((0, 1), repeat=3))
TRIALS = 320
EPS = F(1, 10**5)


def scaled(x):
    return round(x * UNIT)


def signed_columns():
    # Keep both coins and use the actual flux differences on reversal.
    turns = {}
    for t in repair_terms(6, 0):
        b = int(t.flux == 3)
        assert t.flux == 3 * b and 4 * abs(t.amplitude) ** 2 == 1
        back = swap_term(t.left, t.right, t.flux)
        assert back.flux - t.flux == 3 * (1 - 2 * b)
        assert back.amplitude == 1
        turns.setdefault(b, []).append(t.collar[0])
    assert turns == {0: [0, 1], 1: [0, 1]}
    for a, b in product(range(1, 6), repeat=2):
        (term,) = repair_terms(a, b)
        assert (term.left, term.right, term.flux, term.amplitude) == (a, b, 0, 1)
    return turns


def geometry(mounted=False):
    chart, C, A, D, strict, digest = acquire.chart(1, mounted)
    assert tuple(strict) == SEAMS and all(i == 1 for i in strict.values())
    assert sha256(PRIOR.read_bytes()).hexdigest() == PIN
    src = json.loads(PRIOR.read_bytes())
    assert src["archive_sha256"] == digest and src["manifest_sha256"] == acquire.PINS[0]
    assert tuple(map(tuple, src["pairs"])) == SEAMS and src["receiver"][1] == BASE
    colour = src["banks"][0]
    assert colour["q"] == 1 and colour["colour_owners"] == [0, 2, 4, 5, 6, 7, 8, 9]
    assert list(chart.owners) == list(range(80))
    g = nx.Graph(chart.seams)
    assert sorted(g) == list(range(80)) and len(g.edges) == 105
    return chart, C.toarray().astype(int), A, D.toarray().astype(int), g, digest


def probabilities(chart, C, A):
    # Relative excitation amplitudes, with the stationary gradient removed.
    B = C / np.sqrt(A)
    k, V = np.linalg.eigh(B.T @ B)
    assert abs(k[0]) < 1e-11 and k[1] > 1.1 and k[-1] < 9
    k = k[1:]
    omega = np.sqrt(k * (1 - k / 36))
    r = (B @ V[:, 1:]) / np.sqrt(k)
    j = [chart.seams.index(e) for e in SEAMS]

    def no_radiation(bits):
        J = 3 * np.array(bits)
        q = r[j].T @ J
        return float(np.exp(-np.sum(q**2 / (36 * omega))))

    launch = [no_radiation(b) / 8 for b in BITS]
    pay = no_radiation((0, -1, 0))
    assert min(launch) * pay > 1 / 24
    # Independent 110 and 111 draws, with all work outcomes retained.
    assert 8 * launch[7] > 0.917 and 1 - 8 * launch[6] < 0.045
    return dict(
        first_quantum=round(float(2 * omega.min()), 10),
        word_edge_per_launch=[scaled(x) for x in launch],
        second_edge_given_first=scaled(pay),
        probability_111_cheaper=dict(before_upper="45/1000", after_lower="917/1000"),
    )


def gradient_cost(m, v):
    return F(int(v @ m.exact @ v), 18 * m.den)


def address_bank(m, return_site):
    # Each copy changes only the initial visitor address within this bank.
    g = m.graph
    pairs = {i for e in SEAMS for i in e}
    fixed = {0, 2, 4, 5, 6, 7, 8, return_site}
    available = sorted(set(g) - pairs - fixed)
    assert len(available) == 66 and BASE in available
    background = np.zeros(80, dtype=object)
    background[[1, 10, 25]] = -3
    background[list(fixed)] = 1
    impulses = np.zeros((3, 80), dtype=object)
    for k, (a, b) in enumerate(SEAMS):
        impulses[k, a] = 3
        impulses[k, b] = -3

    # Electrical calibration on the launch chart. No joint prices enter.
    def visitor(j):
        q = np.zeros(80, dtype=object)
        q[j] = 1
        return q

    def shifts(j):
        v = m.exact @ (visitor(j) - visitor(BASE))
        return [F(int(u @ v), 9 * m.den) for u in impulses]

    # No energy selection. Average over equally likely A and M at B=1.
    # Project the work at detection and keep every initial reading.
    def unfiltered(site):
        voltage = m.exact @ (
            background
            + visitor(site)
            + impulses[1]
            + (impulses[0] + impulses[2]) * F(1, 2)
        )
        return F(1, 2) - F(voltage[10] - voltage[11], 3 * m.den)

    def prices(j):
        return [
            gradient_cost(
                m, background + visitor(j) + np.array(word, dtype=object) @ impulses
            )
            for word in BITS
        ]

    initial = prices(BASE)
    order = sorted(range(8), key=initial.__getitem__)
    assert order[:2] == [6, 7]
    gap = initial[7] - initial[6]
    bm = initial[7] - initial[6] - initial[5] + initial[4]
    assert 0 < gap < 1 and bm < 0
    dist = nx.single_source_shortest_path_length(g, 66)
    (path,) = list(nx.all_shortest_paths(g, BASE, 66))
    assert set(path[:-1]) <= set(available)
    rows = []
    switched = []
    minimum_gap = 1
    for j in available:
        delta = shifts(j)
        db, dm = delta[1:]
        # Prediction using the calibration and the single eight-word reference.
        forecast = [
            initial[k]
            - initial[0]
            + sum(z * d for z, d in zip(word, delta, strict=True))
            for k, word in enumerate(BITS)
        ]
        predicted = gap + dm < 0
        # Independently compare all eight radiation thresholds.
        raw = prices(j)
        assert [w - raw[0] for w in raw] == forecast
        stops = []
        for b in (0, 1):
            winners = sorted(
                (i for i, t in enumerate(BITS) if t[1] == b), key=raw.__getitem__
            )
            stops.append(winners[0])
            minimum_gap = min(minimum_gap, raw[winners[1]] - raw[winners[0]])
        assert stops == [4, 6 + int(predicted)]
        assert raw[stops[1]] == min(raw)
        winner = stops[1]
        if predicted:
            switched.append(j)
        # On the winning sharp word, reapply the signed native swap.
        q = background + visitor(j) + np.array(BITS[winner], dtype=object) @ impulses
        t = swap_term(4, 5, 0)
        assert (q[10], q[11]) == (0, -3) and t.flux == -3
        after = q.copy()
        after[10] += t.flux
        after[11] -= t.flux
        final = gradient_cost(m, after)
        assert final == raw[winner - 2]
        baseline = initial[4] - initial[6]
        edge = raw[4] - raw[winner] - baseline
        reverse = final - raw[winner] - baseline
        unchanged = raw[4] - raw[6] - baseline
        assert edge == -db + max(F(0), -gap - dm)
        assert reverse == -db - bm * int(predicted)
        assert unchanged == -db
        # Mean cost of the reverse crossing from the selected first edge.
        # The higher post-swap counts contribute to this mean.
        p = m.exact @ q
        mean = F(1, 2) - F(int(p[10] - p[11]), 3 * m.den)
        assert mean >= final - raw[winner]

        pooled = unfiltered(j)
        assert pooled - unfiltered(BASE) == -db
        assert j == BASE or abs(db) > F(8, 10000)
        rows.append(
            dict(
                site=j,
                distance=dist[j],
                incident=[scaled(d) for d in delta],
                edges=[scaled(x) for x in raw],
                after=scaled(final),
                word=int("".join(map(str, BITS[winner]))),
                edge_swap_mean=scaled(mean),
                unfiltered_swap_mean=scaled(pooled),
                edge_ratio=round(float(-edge / db), 9) if db else None,
                swap_ratio=round(float(-reverse / db), 9) if db else None,
            )
        )
    assert minimum_gap > F(3, 1000)
    assert minimum_gap > 8 * EPS
    assert abs(bm) > 8 * EPS
    # Every split-group measurement uses the same probe and direction.
    ref = next(row for row in rows if row["site"] == BASE)
    for row in rows:
        extra = row["edge_swap_mean"] - ref["edge_swap_mean"] + row["incident"][1]
        assert abs(extra + scaled(bm) * int(row["word"] == 111)) <= 2
    return dict(
        return_site=return_site,
        path=path,
        opening_gap=str(gap),
        cross_term=str(bm),
        minimum_gap=str(minimum_gap),
        switched=switched,
        rows=rows,
    )


def compute(mounted=False):
    chart, C, A, _, g, digest = geometry(mounted)
    signed_columns()
    m = Meter(g)
    banks = [address_bank(m, site) for site in (9, 12)]
    assert banks[0]["switched"] == [45, 64, 65, 67] and not banks[1]["switched"]
    assert banks[0]["cross_term"] == banks[1]["cross_term"]
    # Require one ground exposure per word and, for B=1, its reverse edge too.
    fail = 2 * 66 * 8 * F(23, 24) ** TRIALS
    assert fail < F(1, 100)
    return dict(
        release=acquire.native.RELEASE,
        level=1,
        seed=2026120113,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=digest,
        prior_sha256=PIN,
        contacts=list(map(list, SEAMS)),
        unit=UNIT,
        reference=BASE,
        words=["".join(map(str, b)) for b in BITS],
        calibration=probabilities(chart, C, A),
        trials_per_placement=TRIALS,
        miss_probability_upper=round(float(fail) + 1e-10, 10),
        work_error=str(EPS),
        banks=banks,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "result.json"
    result = compute(args.archive)
    if args.write:
        path.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    assert json.loads(path.read_text()) == result
    print("Verified all 132 placements and their lowest reported work.")
