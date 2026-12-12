"""Bound the field at every whole exchange of a symmetric transfer."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
import sympy as sp
from ..radiation_exchange.spectrum import polynomial

from ..common_motion import move as d
from ..common_motion.floor import UNIT, up
from ..gradient_release.cycles import plan
from ..contrast_floor.measure import root as sqrt_round

HERE = Path(__file__).resolve().parent
S = 10**7
CASES = ("neutral", "positive")
FORMS = ("together", "apart")


def root(x):
    return sqrt_round(x, True)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def compile_slots(g, start, end, kicks, swaps):
    """Compile before and after the central displacement with the same identities."""
    edges = sorted(g.edges)
    sets = []
    for s in (start, end):
        _, _, _, instr = plan(g, edges, kicks, 13, s)
        sets.append(
            [b"".join(p + lap * n + p[::-1] for p, lap, n in line) for line in instr]
        )
    return sets[0][1:][::-1] + [bytes(swaps) + sets[1][0]] + sets[1][1:]


def impulses(g, labels, order, start):
    """Keep every individual booking. Each row indexes its two incoming stocks."""
    edges = sorted(g.edges)
    shifts = np.zeros((len(order), 10), int)
    for i, k in enumerate(order):
        a, b = edges[k]
        x, y = labels[a], labels[b]
        if x in start:
            shifts[i, start.index(x)] -= 1
        if y in start:
            shifts[i, start.index(y)] += 1
        labels[a], labels[b] = y, x
    return shifts


def gram(c, e, b):
    eb = (e @ c.C) @ b.T
    return e @ e.T + (b * c.area) @ b.T - (eb + eb.T) * F(1, 6)


def prefix(c, e, b, word, changes, q):
    """Exact integral writes relative to a downward-rounded start to this slot."""
    matrix = gram(c, e, b)
    first = np.array(
        [int((x * S) // 1) for x in ((q @ matrix) * q).sum(axis=1)], np.int64
    )
    slope = 2 * e - (b @ c.C.T) * F(1, 3)
    grid = np.array([[int(v * S // 1) for v in row] for row in slope], np.int64)
    assert np.max(np.abs(grid)) < 10**11 and np.max(np.abs(first)) < 10**14
    n = len(word)
    assert (
        n < 200000 and np.max(np.abs(q)) <= 3 and np.max(np.sum(abs(q), axis=1)) == 12
    )
    if not n:
        return (int(first.max()), 0, int(first.argmax())), (int(first.sum()), 0), 1
    ids = np.frombuffer(word, dtype=np.uint8)
    hist = np.zeros_like(changes)
    for edge in np.unique(ids):
        j = np.flatnonzero(ids == edge)
        hist[j[1:]] = np.cumsum(changes[j[:-1]], axis=0)
    assert np.max(abs(hist)) < 1024
    # Each rounded coefficient multiplies only the net shift.
    delta = changes @ q.T
    assert np.max(abs(delta)) <= 4
    variation = (grid[:, ids].T @ q.T + S * (2 * (hist @ q.T) + delta)) * delta
    assert np.max(abs(variation)) < 10**13
    prices = first + np.cumsum(variation, axis=0)
    assert np.max(np.abs(prices)) < 10**15
    ix, j = map(int, np.unravel_index(prices.argmax(), prices.shape))
    means = prices.sum(axis=1)
    k = int(means.argmax())
    return (int(prices[ix, j]), ix + 1, j), (int(means[k]), k + 1), 1 + 48 * n


def advance(c, e, b):
    b = b - ((e @ c.C) / c.area) * F(1, 3)
    e = e + (b @ c.C.T) * F(1, 3)
    return e, b


def run_route(g, c, m, record, spec, design, form):
    start = record["start"]
    previous = record[form]
    end = previous["end"]
    q = np.array([z["q"] for z in spec["rows"]], int)

    def grad(s):
        return m.exact[s] @ c.D * F(1, m.den)

    old, new = grad(start), grad(end)
    bare, word = d.transfer(sorted(g.edges), d.source.opening_tree(g), start, end)
    assert word == previous["bare_swaps"]
    kicks = (
        np.array([design[i, j] for i, j in zip(start, end, strict=True)]).transpose(
            1, 0, 2
        )
        @ c.C.T
    )
    assert kicks.shape == (7, 10, 105) and not (kicks @ c.D.T).any()
    slots = compile_slots(g, start, end, kicks, word)
    e = old.copy()
    b = np.full((10, 27), F(0), dtype=object)
    labels = list(range(80))
    sharp, mean = [], []
    err = 0
    for slot, seq in enumerate(slots):
        changes = impulses(g, labels, seq, start)
        total = np.zeros_like(bare)
        np.add.at(total.T, np.frombuffer(seq, dtype=np.uint8), changes)
        assert np.array_equal(total, kicks[abs(slot - 6)] + (bare if slot == 6 else 0))
        assert [labels[j] for j in (start if slot < 6 else end)] == start
        peak, avg, tol = prefix(c, e, b, seq, changes, q)
        sharp.append((*peak, slot))
        mean.append((*avg, slot))
        err = max(err, tol)
        e = e + total
        if slot < 12:
            e, b = advance(c, e, b)
    residual = e - new
    assert not (residual @ c.D.T).any()
    R = F(spec["residual_radius"])

    def report(peaks, num):
        value, *where = max(peaks)
        w = F(value, num * S)
        return dict(
            at=where,
            lower=int((sqrt_round(w - F(err, S)) - R) ** 2 / 18 - F(1, 10**64)),
            upper=1 + int((root(w + F(err, S)) + R) ** 2 / 18 + F(1, 10**64)),
        )

    ans = dict(
        steps=[len(v) for v in slots],
        programme_sha256=sha256(b"\xff".join(slots)).hexdigest(),
        sharp=report(sharp, 1),
        mean=report(mean, 81),
    )
    return ans, gram(c, residual, b), gram(c, new, np.full_like(b, F(0))), q


def setup(mounted):
    data, g = d.support.source(mounted)
    c = d.chart(g, mounted)
    m = d.source.Meter(g)
    prior = json.loads((d.HERE / "result.json").read_text())
    pulses = json.loads((HERE / "pulses.json").read_text())
    design = {
        tuple(j): v
        for j, v in zip(
            pulses["sites"], np.array(pulses["post"]).transpose(1, 0, 2), strict=True
        )
    }
    assert (
        data["level1_manifest_sha256"] == prior["manifest_sha256"] == d.support.MANIFEST
    )
    assert data["sphere_sha256"] == prior["archive_sha256"]
    assert d.test_inputs() == 36
    return data, g, c, m, prior, design


CAP = 28672
WIDTH = 16384
RADIUS = CAP // 2
MARGIN = CAP + 12
TAIL = F(1, 10**180)
EPS = F(1, 10**80)


def reference(m, g, mounted):
    d0 = int(18 * m.den)
    poly, _ = polynomial(mounted)
    intervals = [
        ab
        for ab, n in poly.intervals(eps=sp.Rational(1, 10**32))
        if ab[0] > 0 and n == 1
    ]
    assert len(intervals) == 26
    ticks = []
    for a, b in intervals:
        assert 2 < a < b < 6 and d0 * a // 1 == d0 * b // 1
        ticks.append(str(int(d0 * a // 1)))
    R = m.exact.diagonal()
    resistance = R[:, None] + R[None, :] - 2 * m.exact
    assert np.max(resistance) < 6 * m.den and len(g) == 80
    # ln 2 > 0.69, ln 10 < 2.31.
    assert F(69, 100) * CAP - 17000 > 6 * 180 * F(231, 100)
    assert 5 * 10**6 + 1 < 10**10
    assert 26 * (RADIUS + WIDTH) < d0
    states = (d0 * (2 * MARGIN + WIDTH) + 1) * (2 * RADIUS + WIDTH + 1) ** 26
    return dict(
        denominator=str(d0),
        width=WIDTH,
        cap=CAP,
        initial_upper=MARGIN + WIDTH + 1,
        labels=str(states),
        quantum_ticks=ticks,
    )


def spread(x, delta):
    # Coordinate variance of the joint translation on any coherent field of work <= x.
    u = x / 2
    return root(6 * x + max(abs(delta), abs(x - delta)) ** 2 + u + u * u)


def same_meter(m, c, g, end):
    # Separate detector after delivery. No supply assumption for this instrument.
    closing = json.loads((d.HERE / "drives.json").read_bytes())
    acts = (
        np.array(closing["post"])[:, [closing["sites"].index(i) for i in end]] @ c.C.T
    )
    e, b = d.close(c, d.source.columns(g, d.source.opening_tree(g), end), acts)
    e = e - m.exact[end] @ c.D * F(1, m.den)
    return gram(c, e, b)


def certify(data, g, c, m, prior, design, name, form):
    spec = data[name]
    previous = prior[name]
    start = previous["start"]
    end = previous[form]["end"]
    peaks, A, G, q = run_route(g, c, m, previous, spec, design, form)
    assert peaks["sharp"]["upper"] < 17000 and sum(peaks["steps"]) < 10**6
    C = same_meter(m, c, g, end)
    s = json.loads((HERE.parent / "contrast_floor/readings.json").read_bytes())[
        "comparisons"
    ]
    R = F(spec["residual_radius"])
    x0 = R**2 / 18
    j0 = spread(x0, 0)
    work = F(0)
    shifts = []
    for row, v in zip(spec["rows"], q, strict=True):
        cost = (v @ G @ v) / 18
        before = F(row["gradient"])
        assert (cost * m.den * 18).denominator == (before * m.den * 18).denominator == 1
        x = (R + root(v @ A @ v)) ** 2 / 18
        work += x + cost
        shifts.append(F(22, 7) * (j0 + spread(x, before - cost)) / WIDTH + EPS)
    work = work / 81 + F(1, 10**64)
    assert (work - F(spec["release"]) < F(1, 150)) == (form == "together")
    ideal, total = F(0), F(0)
    n = 0
    for i, v in enumerate(q):
        for j, u in enumerate(q):
            pair = np.flatnonzero(u != v)
            if len(pair) != 2:
                continue
            a, b = pair
            assert u[a] == v[b] and v[a] == u[b]
            key = ",".join(
                map(str, sorted((start[a], start[b]), key=d.source.END.index))
            )

            def gap(M):
                return root(M[a, a] + M[b, b] - 2 * M[a, b])

            distance = (
                int(abs(u[a] - v[a]))
                * (root(F(s[key]["unit_squared_norm"])) + gap(A) + gap(C))
                / 6
            )
            ideal += distance**2 / 2
            total += (distance + shifts[i] + shifts[j]) ** 2 / 2 + TAIL
            n += 1
    assert n == 648
    peaks.update(
        bookings=sum(peaks["steps"]),
        released_upper=up(work),
        mean_change_upper=up(work - F(spec["release"])),
        ideal_deficit_upper=up(ideal / 81),
        exchange_deficit_upper=up(total / 81),
        supply_distance_upper=up(max(shifts)),
    )
    assert peaks["exchange_deficit_upper"] < 10**6, peaks
    return peaks


def compute(mounted=False):
    data, g, c, m, prior, design = setup(mounted)
    assert (
        digest(HERE.parent / "contrast_floor/readings.json") == prior["contrast_sha256"]
    )
    assert digest(d.HERE / "drives.json") == prior["programme_sha256"]
    ans = dict(
        release=data["release"],
        manifest_sha256=prior["manifest_sha256"],
        archive_sha256=prior["archive_sha256"],
        previous_sha256=digest(d.HERE / "result.json"),
        pulses_sha256=digest(HERE / "pulses.json"),
        unit=UNIT,
        store=reference(m, g, mounted),
        quiet=prior["quiet"],
    )
    for name in CASES:
        ans[name] = {
            form: certify(data, g, c, m, prior, design, name, form) for form in FORMS
        }
        charge = ans[name]["apart"]["mean_change_upper"]
        # Count an idle cutoff failure against an attempted split.
        rate = F(UNIT, 150 * charge)
        assert 0 < rate < 1
        ans[name]["split_ppm"] = int(10**6 * rate * (1 - TAIL))
        assert (
            ans[name]["together"]["released_upper"]
            < prior[name]["allowed_upper"]
            < prior["floor"][name]
        )
    return ans


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = json.dumps(compute(args.archive), indent=2) + "\n"
    path = HERE / "result.json"
    if args.write:
        path.write_text(text)
    assert path.read_text() == text
    print("Four finite drives checked at every exchange.")
