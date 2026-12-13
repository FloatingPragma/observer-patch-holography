"""Two exact prices, a finite spare work window, and unresolved neutral losses."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from math import exp, factorial
import json
import sys

import networkx as nx
import numpy as np
import sympy as sp

from ..carried_groups import measure as prior
from ..radiation_exchange import spectrum

HERE = Path(__file__).parent
m = prior.m
src = m.src
source = prior.source
(a, b, x, y), PAIRS = src.MAIN
TIPS = sum(PAIRS[1:], ())
FIXED = {b, x, *TIPS}
AVAILABLE = sorted(set(range(80)) - FIXED)
UNIT = 10**15
START = (a, *PAIRS[0], y)
FINISH = (*prior.MATCHED["A"], y)


def cfg(r, k):
    w, i, j, p = r
    return tuple(sorted((*TIPS, i, j))), tuple(sorted(((w, x)[k // 2], (b, p)[k % 2])))


def exact(g, meter):
    cases = [cfg(r, k) for r in (START, FINISH) for k in range(4)]
    tags, trials, hits = src.search.compare(meter, cases)
    assert hits == [[v] for v in cases]
    assert src.small_charges(meter, cases) == 0
    # No preassigned grouping or location of any holder.
    rows = []
    for k, v in enumerate(cases):
        options = list(src.separated(g, v, k % 2))
        other = list(src.separated(g, v, 1 - k % 2))

        def parts(items):
            counts = Counter(s[0] for s in items)
            return [counts[j] for j in range(1, 4)]

        def sample(items):
            return next(([t, p] for n, t, p in items if n > 1), [])

        rows.append(
            dict(
                price=str(meter.work(v)),
                parts=parts(options),
                changed=parts(other),
                example=sample(options),
                other=sample(other),
            )
        )
    return dict(tags=tags, candidates=trials, patterns=len(cases), rows=rows)


def prices(meter, k):
    # Insert two unknown colour locations and any moving lower sites.
    fixed = {i: 1 for i in TIPS}
    if k >= 2:
        fixed[x] = -3
    if k % 2 == 0:
        fixed[b] = -3
    H = meter.exact
    u = sum(q * H[i, :] for i, q in fixed.items())
    base = sum(q * u[i] for i, q in fixed.items())

    def price(r):
        w, i, j, p = r
        v = base + 2 * (u[i] + u[j] + H[i, j]) + H[i, i] + H[j, j]
        if k < 2:
            v += 9 * H[w, w] - 6 * (u[w] + H[w, i] + H[w, j])
        if k % 2:
            v += 9 * H[p, p] - 6 * (u[p] + H[p, i] + H[p, j])
            if k < 2:
                v += 18 * H[w, p]
        return v

    return price


def detached(g):
    remote = [i for i in AVAILABLE if not FIXED.intersection(g[i])]
    for k in remote:
        for i, j in combinations(sorted(set(g[k]).intersection(remote)), 2):
            t = {i, j, k}
            for w in sorted(t):
                for p in AVAILABLE:
                    if p not in t:
                        yield w, *sorted(t - {w}), p


def unique(g, r, k):
    w, i, j, p = r
    low = set(cfg(r, k)[1])
    rows = m.statuses(g, ((i, j), *PAIRS[1:]), {w, p, b, x}, low, k % 2)
    return rows == ([[w, b, x]], [2])


def compare(g, meter, k, records):
    D = 18 * meter.den
    price = prices(meter, k)
    initial, final = price(START), price(FINISH)
    d = final - initial
    assert F(d, D) == meter.work(cfg(FINISH, k)) - meter.work(cfg(START, k))
    costs = sorted((price(r) - initial, r) for r in records)
    nearest = min(costs, key=lambda pair: min(abs(pair[0]), abs(pair[0] - d)))
    best = min(costs, key=lambda pair: abs(pair[0]))
    allowed = [r for n, r in costs if abs(n) <= abs(d)]
    assert all(n != 0 and n != d for n, r in costs)

    def report(v):
        n, r = v
        assert F(n, D) == meter.work(cfg(r, k)) - meter.work(cfg(START, k))
        return [list(r), str(F(n, D))]

    return dict(
        word=src.KEYS[k],
        shift=str(F(d, D)),
        closest=report(nearest),
        smallest=report(best),
        wide=len(allowed),
    ), costs


def tightened(g, costs, d, D):
    joined = sorted((abs(n), n, r) for n, r in costs if g.has_edge(r[1], r[2]))
    passed = next((a, n, r) for a, n, r in joined if unique(g, r, 3))
    assert passed[0] > abs(d)
    reason = Counter()
    signed = []
    for n, r in costs:
        if abs(n) > abs(d):
            continue
        if not g.has_edge(r[1], r[2]):
            reason["separate"] += 1
        else:
            assert not unique(g, r, 3)
            reason["alias"] += 1
            w, i, j, p = r
            _, parts = m.statuses(
                g, ((i, j), *PAIRS[1:]), {w, p, b, x}, set(cfg(r, 3)[1]), 1
            )
            if parts == [2]:
                signed.append((abs(n), n, r))
    _, delta, example = min(signed)
    assert len(signed) == 10
    return dict(
        reject=dict(reason),
        signed_count=len(signed),
        signed=list(example),
        signed_price=str(F(delta, D)),
        first=list(passed[2]),
        price=str(F(passed[1], D)),
    )


def line_prices(mounted, archive):
    poly, sha = spectrum.polynomial(mounted)
    assert sha == archive and spectrum.certify(poly) == [[2, 25, 25], [52]]
    intervals = [
        v for v, h in poly.intervals(eps=sp.Rational(1, 10**23)) if h == 1 and v[0] > 0
    ]
    assert len(intervals) == 26
    assert all(int(lo * UNIT) == int(hi * UNIT) for lo, hi in intervals)
    return [int(lo * UNIT) for lo, hi in intervals]


def windows(lines, values, D, d):
    # Price differences already exclude exact allowed patterns.
    assert 5 * lines[0] < 2 * lines[-1] + UNIT and 6 * lines[0] > 2 * lines[-1] + UNIT
    assert min(values) > -D // 2 and abs(d) * 50 < D
    entries = sorted((n * UNIT // D, r) for n, r in values.items())
    floor = np.array([v for v, r in entries], dtype=np.int64)
    # Among all output number words, keep every sum cheap enough to matter.
    outputs = sorted(
        (sum(lines[i] for i in a), a)
        for j in range(6)
        for a in combinations_with_replacement(range(26), j)
        if sum(lines[i] for i in a) <= 2 * lines[-1] + UNIT + 10
    )
    prices = np.array([z for z, _ in outputs], dtype=np.int64)
    rows = []
    for n in range(3):
        worst = None
        for source_word in combinations_with_replacement(range(26), n):
            total = sum(lines[i] for i in source_word)
            for return_bit in (0, 1):
                target = total + (return_bit * d * UNIT // D) - prices
                left = np.searchsorted(floor, target)
                for shift in (0, -1):
                    z = (left + shift).clip(0, len(floor) - 1)
                    err = abs(floor[z] - target)
                    j = int(err.argmin())
                    candidate = (
                        int(err[j]),
                        source_word,
                        outputs[j][1],
                        return_bit,
                        entries[z[j]][1],
                    )
                    if worst is None or candidate < worst:
                        worst = candidate
        gap, source_word, target_word, bit, r = worst
        assert 10 < gap < UNIT // 20
        rows.append(
            dict(
                floor=gap - 10,
                input=[i + 1 for i in source_word],
                output=[i + 1 for i in target_word],
                reference=bit,
                sites=list(r),
            )
        )
    return rows


def arbitrary(g, meter, k):
    # For U first the mobile weak is neutral. Any remaining site is possible.
    price = prices(meter, k)
    initial, final = price(START), price(FINISH)
    values = {}
    ties = []
    count = 0
    for i, j in combinations(AVAILABLE, 2):
        rest = [v for v in AVAILABLE if v not in (i, j)]
        for p in rest if k % 2 else rest[:1]:
            count += 1
            w = next(z for z in rest if z != p)
            case = w, i, j, p
            n = price(case)
            if n not in (initial, final):
                values[n - initial] = case
                continue
            # Group at least one of the remaining uppers with the two colours.
            assert g.has_edge(i, j)
            vacancies = set(rest) - ({p} if k % 2 else set())
            valid = sorted((set(g[i]) | set(g[j])) & vacancies)
            yes = no = 0
            for stocks in combinations(vacancies, 2 - k % 2):
                if set(stocks).intersection(valid):
                    yes += 1
                else:
                    no += 1
            ties.append(
                dict(
                    returned=int(n == final),
                    pair=[i, j],
                    partner=p if k % 2 else None,
                    near=valid,
                    retained=yes,
                    lost=no,
                )
            )
    assert len(ties) == 2
    return count, ties, values


def neutral_guard(g, k):
    # No fixed holders. Require the same signs at the three tagged contacts.
    output = []
    for pat in (START, FINISH):
        colours, minus = cfg(pat, k)
        available = sorted(set(g) - set(colours) - set(minus))

        def ring(pair):
            return sorted(set(available) & (set(g[pair[0]]) | set(g[pair[1]])))

        first = ring(pat[1:3])
        second = ring(PAIRS[1]) if k % 2 else []
        assert len(available) == 72 and set(first).isdisjoint(second)
        assert x in g[55] and (k % 2 or b in g[52])
        assert k == 2 or all(not g.has_edge(y, i) for i in colours)
        hist = Counter()
        examples = []
        for u, v in combinations(available, 2):
            n = sum(
                i in first and (not second or j in second) for i, j in ((u, v), (v, u))
            )
            hist[n] += 1
        # One positive/negative pair per indispensable site. For UU
        # keep one upper in the opposite set. For UL leave it remote.
        untested = sorted(set(available) - set(first + second))
        for i in first + second:
            j = untested[0] if not second else (first if i in second else second)[0]
            examples.append([i, j, untested[1]])
        output.append(
            dict(
                first=first,
                second=second,
                answers=[hist[i] for i in (0, 1, 2)],
                tests=examples,
            )
        )
    # A real post-relocation failure: one equal-charge local exchange.
    assert g.has_edge(34, 35) and 35 not in FIXED and 35 not in output[1]["first"]
    term = prior.prev.swap(4, 0)
    assert (term.left, term.right, term.flux, term.amplitude) == (0, 4, 0, 1)
    low = set(cfg(FINISH, k)[1])
    _, parts = m.statuses(g, (FINISH[1:3], *PAIRS[1:]), {35, b, x, y}, low, k % 2)
    assert not parts
    return output


def rates(field, t, k, row):
    u = t.seams.index((a, x))
    v = t.seams.index((y, b))
    powers = abs(3 * (field.write[:, u] - (k % 2) * field.write[:, v])) ** 2
    mean = float(sum(powers))
    assert mean < (0.03 if k == 2 else 0.065)
    row["mean"] = round(mean * UNIT)
    for r in row["all_windows"] + row["whole_windows"]:
        p = exp(-mean)
        for j, n in Counter(r["input"]).items():
            p *= powers[j - 1] ** n / factorial(n)
        assert p > 1e-7
        r["incident_rate"] = round(float(p) * UNIT)


def run(mounted=False):
    t, C, area, D, _, sha = source.chart(1, mounted)
    prev = prior.HERE / "result.json"
    old = json.loads(prev.read_bytes())
    assert old["manifest_sha256"] == source.PINS[0] and old["archive_sha256"] == sha
    g = nx.Graph(t.seams)
    meter = src.prior.Meter(g)
    den = 18 * meter.den
    glob = exact(g, meter)
    lines = line_prices(mounted, sha)
    field = src.prior.loc.Field(C.toarray(), area, t.seams, 1)
    records = list(detached(g))
    assert len(set(records)) == len(records) == 29181
    rows = []
    for k in range(4):
        row, costs = compare(g, meter, k, records)
        assert row["shift"] == old["layouts"][0]["reference"]["costs"][k]["matched"]
        if k >= 2:
            d = int(F(row["shift"]) * den)
            count, ties, values = arbitrary(g, meter, k)
            row.update(
                patterns=count,
                ties=ties,
                all_windows=windows(lines, values, den, d),
                whole_windows=windows(lines, dict(costs), den, d),
            )
            row["guard"] = neutral_guard(g, k)
            rates(field, t, k, row)
            if k == 3:
                row["tight"] = tightened(g, costs, d, den)
        rows.append(row)
    return dict(
        release=old["release"],
        manifest_sha256=source.PINS[0],
        archive_sha256=sha,
        prior_sha256=source.digest(prev),
        seed=old["seed"],
        unit=UNIT,
        lines=lines,
        global_test=glob,
        detached=len(records),
        rows=rows,
    )


if __name__ == "__main__":
    data = run("--mounted" in sys.argv)
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(data, indent=2) + "\n")
    assert json.loads(path.read_bytes()) == data
    print("Checked the movable companion, neutral losses and work bands.")
