"""Reconstruct first signs, statistical sections and independent pulse returns."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import isclose, log, prod, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PLANS = run_path(str(HERE / "acquire_first_signs.py"))["PLANS"]
ARCHIVES = {
    1225: "d37173e2a9c0251ea6d95a319b0d81bb524afb61d8590f10d771076b62da8d10",
    1352: "292b49da1f17da868e757e5b0763d15f45270de52930986e1234f816fcc04c21",
}


def checked_block(rows, batches, network, doors, empty):
    """Recover each grant segment independently via the frontier of active payers."""
    links, initial, slots = network
    words = defaultdict(list)
    for row, (payer, amount) in zip(rows, batches, strict=True):
        live = {payer: amount}
        reports = defaultdict(list)
        assert payer not in empty
        while live:
            # All active payers here are on one lane and have at most three.
            arrivals = defaultdict(list)
            for u, n in live.items():
                assert 0 < n <= 3
                for _ in range(n):
                    k = doors.get(u, initial[u])
                    doors[u] = (k + 1) % 3
                    reports[u].append(k)
                    v = links[u][k]
                    if v in links:
                        arrivals[v].append(slots[v, u])
            live = {}
            for v, received in arrivals.items():
                reports[v].extend(sorted(received))
                n = len(received) - int(v in empty)
                empty.discard(v)
                if n:
                    live[v] = n
        assert len(row) == len(reports)
        assert all(a[0] < b[0] for a, b in zip(row, row[1:]))
        for u, word in row:
            data = bytes.fromhex(word)
            assert data == bytes(reports[u])
            words[u].extend(data)
    return words


def counts(words, u):
    return sum(k < 3 for k in words[u]), sum(k >= 3 for k in words[u])


def volume_and_area(radii, opposite):
    # General edges. No orthogonality assumed.
    a, b, c = radii
    x, y, z = opposite
    h = (a + b - z) / 2
    j = (a + c - y) / 2
    k = (b + c - x) / 2
    det = a * b * c + 2 * h * j * k - a * k * k - b * j * j - c * h * h
    assert det > 0
    return det / 36, (a * x - (h - j) ** 2) / 16


def closed_area(p):
    """Enclose O and the first leaf. Move the cut to hold the inside volume."""
    a, b, c = p
    lo, hi = 0.5, 1.0
    total = sqrt(a * b * c) / 6
    target = 1 / (36 * sqrt(3))
    for _ in range(56):
        t = (lo + hi) / 2
        if t * t * (3 - 2 * t) * total < target:
            lo = t
        else:
            hi = t
    assert isclose(t * t * (3 - 2 * t) * total, target, abs_tol=1e-14)
    cut = t * (1 - t) * sqrt(a * (b + c))
    sides = (2 * t - t * t) * (sqrt(a * b) + sqrt(a * c)) / 2
    caps = t * t * (sqrt(b * c) + sqrt(a * b + b * c + c * a)) / 2
    return t, cut + sides + caps


def check_closed(data, i, j, k):
    eta = 8 * log(1.5) / (1 + 1 / sqrt(2))
    p0 = (F(1, 3),) * 3
    t0, a0 = closed_area(p0)
    assert isclose(t0, 0.5)
    # Each direction towards one of the 54 settings, and its opposite.
    counts = Counter((x, doors[i]) for x, doors, *_ in data)
    h0 = -sum(n / 54 * log(n / 54) for n in counts.values())
    for x, doors, *_ in data:
        slopes = []
        for eps in (F(-1, 120), F(1, 120), F(-1, 120000), F(1, 120000)):
            probs = {
                u: (1 - eps) * F(n, 54) + eps * int(u == (x, doors[i]))
                for u, n in counts.items()
            }
            assert min(probs.values()) > 0
            p = tuple(
                sum(m for (leaf, _), m in probs.items() if leaf == u) for u in (i, j, k)
            )
            assert min(p) >= F(32, 100) and max(p) <= F(35, 100)
            s = sum((a - F(1, 3)) ** 2 for a in p)
            t, area = closed_area(p)
            h = -sum(y * log(y) for y in probs.values())
            assert 0.5 < t <= 0.5 + 0.83 * s
            assert h0 + eta * a0 - (h + eta * area) >= 0.12 * s
            slopes.append((area - a0) / eps)
        exact = (1 + 1 / sqrt(2)) * (int(i == x) - 1 / 3) / 8
        assert isclose(sum(slopes[2:]) / 2, exact, abs_tol=1e-8)
    # Outside the local box, keep the plane parallel and the enclosed volume fixed.
    far = [F(1, 24), F(23, 48), F(23, 48)]
    probs = defaultdict(F)
    for x, doors, *_ in data:
        probs[x, doors[i]] += far[(i, j, k).index(x)] / 18
    h = -sum(y * log(y) for y in probs.values())
    t, area = closed_area(far)
    assert 0.9245 < t < 0.9247
    assert 0.0461 < h - h0 + eta * (area - a0) < 0.0462
    return eta


def test_geometry(data):
    # Entries are (measured last payee, last doors, four first signs, echoes).
    assert len(data) == 54
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):

        def edges(row):
            t = row[2]

            def dist(u, v):
                return (t[u] - t[v]) ** 2

            return tuple(dist(3, h) for h in (i, j, k)) + (
                dist(j, k),
                dist(i, k),
                dist(i, j),
            )

        eta = check_closed(data, i, j, k)
        assert 1.90 < eta < 1.91
        vectors = list(map(edges, data))
        mean = tuple(F(sum(col), 54) for col in zip(*vectors))
        assert mean == (F(1, 3),) * 3 + (F(2, 3),) * 3
        v2, a2 = volume_and_area(mean[:3], mean[3:])
        assert (v2, a2) == (F(1, 972), F(1, 72))
        inner = Counter((row[0], row[1][i]) for row in data)
        assert sorted(inner.values()) == [6] * 6 + [9] * 2
        for row, m in zip(data, vectors, strict=True):
            # Mixture with one setting. Use exact polynomial slopes at zero.
            def measures(t):
                v = tuple(p + t * (q - p) for p, q in zip(mean, m, strict=True))
                return volume_and_area(v[:3], v[3:])

            # Use small t so both signed perturbations keep full rank.
            h = F(1, 20)
            u, w = measures(h), measures(-h)
            u2, w2 = measures(2 * h), measures(-2 * h)
            dv = (8 * (u[0] - w[0]) - (u2[0] - w2[0])) / (12 * h)
            da2 = (u[1] - w[1]) / (2 * h)
            # dH/ln(3/2) from the two sizes of measured bins.
            dh = F(1, 3) - int(inner[row[0], row[1][i]] == 9)
            assert dv == 0 and dh + 48 * da2 == 0

        # Two finite, equal-volume enrollments, with different section areas.
        def reweight(p):
            weights = [p[x] / 18 for x, *_ in data]
            assert sum(weights) == 1
            d = tuple(
                sum(w * m[z] for w, m in zip(weights, vectors, strict=True))
                for z in range(6)
            )
            v, a = volume_and_area(d[:3], d[3:])
            assert v == prod(p) / 36 and a == p[i] * (1 - p[i]) / 16
            probs = defaultdict(F)
            for (x, t, *_), w in zip(data, weights, strict=True):
                probs[x, t[i]] += w
            return v, a, -sum(x * log(x) for x in probs.values())

        for h in (F(1, 12), F(1, 1200)):
            p = [F(1, 3)] * 3
            p[i] += h
            p[j] -= h
            v1, a1, H1 = reweight(p)
            p[i], p[j] = p[j], p[i]
            v2, a2, H2 = reweight(p)
            assert v1 == v2 and a1 > a2
            assert isclose(H2 - H1, float(2 * h) * log(1.5), abs_tol=1e-14)
            if h < F(1, 1000):
                assert (
                    abs((H2 - H1) / (sqrt(a1) - sqrt(a2)) - 8 * sqrt(2) * log(1.5))
                    < 1e-4
                )


def forecast(prior, L, c, links, slots):
    """Predict every entry at c from the four earlier, unsegmented books."""
    h = tuple([links[u][k] for k in prior[u] if k < 3].index(c) + 1 for u in L)
    x = [k for k in prior[c] if k < 3][-1]
    assert h[x] < 3
    start = [(x + 1 + n) % 3 for n in range(3)]
    book = start.copy()
    first = tuple(i for i in start if h[i] == 1)
    batch = first
    n = 0
    while batch:
        book.extend(sorted(slots[c, L[i]] for i in batch))
        due = start[n : n + len(batch)]
        assert len(due) == len(batch)
        book.extend(due)
        n += len(batch)
        batch = tuple(i for i in due if h[i] == 2)
    return (x, h), book, n, tuple(tuple(prior[u]) for u in (c, *L))


def check_predictions(predictions, rev):
    assert len(predictions) == 54
    assert Counter(n for _, n, _ in predictions.values()) == {
        0: 12,
        1: 15,
        2: 15,
        3: 12,
    }
    # Prior centre alone and the same first replies need not fix later ones.
    if not rev:
        a, b = [predictions[0, (2, y, 1)] for y in (3, 2)]
        assert a[2][0] == b[2][0] and (a[1], b[1]) == (1, 2)
        assert a[0] == b[0][: len(a[0])]
    # Change the joint law at one X while keeping every pair of leaf reports.
    for x in range(3):
        diff = {h: -1 if sum(h) % 2 == 0 else 1 for h in product((1, 2), repeat=3)}
        assert all((x, h) in predictions for h in diff)
        for i, j in combinations(range(3), 2):
            for u, v in product((1, 2), repeat=2):
                assert sum(w for h, w in diff.items() if (h[i], h[j]) == (u, v)) == 0
        if x == 2:
            # Compare every complete prior book of the centre plus any two leaves.
            for i, j in combinations(range(3), 2):
                margin = Counter()
                for h, w in diff.items():
                    books = predictions[x, h][2]
                    margin[books[0], books[1 + i], books[1 + j]] += w
                assert set(margin.values()) == {0}
            assert sum(w * predictions[x, h][1] for h, w in diff.items()) == 1
        # Three consecutive receipts immediately after the launch.
        assert (
            sum(
                w
                for h, w in diff.items()
                if all(k >= 3 for k in predictions[x, h][0][3:6])
                and len(predictions[x, h][0]) >= 6
            )
            == 1
        )


def selection_control(data):
    """Compare mixed reports with a choice made using the actual replies."""
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        independent, selected = Counter(), Counter()
        outside = 0
        for x, d, signs, echoes in data:
            for h in (3, j, k):
                independent[x, d[i], signs[h]] += 1
            options = set(echoes) & {j, k}
            h = options.pop() if len(options) == 1 else 3
            selected[x, d[i], signs[h]] += 3
            outside += int(h != 3)
        assert independent == selected and outside == 26


def echoes_check(data):
    for x in range(3):
        records = [a[3] for a in data if a[0] == x]
        assert len(records) == 18
        for i in range(3):
            assert sum(i in a for a in records) == (9 if i == x else 6)
        for i, j in combinations(range(3), 2):
            assert sum(i in a and j in a for a in records) == (3 if x in (i, j) else 2)
        assert sum(len(a) == 3 for a in records) == 1
        assert any(not a for a in records)
    assert Counter(len(a[3]) for a in data) == {0: 12, 1: 24, 2: 15, 3: 3}


def panel_check(c, rev, rows, links, initial):
    L = links[c]
    four = [c, *L]
    ports = [u for h in L for u in links[h] if u != c]
    far = [links[u][initial[u]] for u in ports]
    assert len(set(four + ports + far)) == 16
    slots = {
        (u, v): k + 3
        for u in links
        for k, v in enumerate(sorted((v for v in links[u] if v in links), reverse=rev))
    }
    network = links, initial, slots
    cases = set()
    control = Counter()
    predictions = {}
    data = []
    for setting, extra, prep, arms in rows:
        case = tuple(setting), extra
        assert case not in cases
        cases.add(case)
        doors = dict(zip(four, setting, strict=True))
        empty = set(ports + far)
        if extra:
            empty.remove(1457)
        prior = checked_block(
            prep, [(v, 1) for v in L for _ in range(2)], network, doors, empty
        )
        assert all(counts(prior, v) == (3, 1) for v in L)
        assert counts(prior, c) == (3, 3)
        assert all(doors[v] == d for v, d in zip(four, setting, strict=True))
        assert empty == (set(far) - ({1580} if extra else set()))

        def previous(u):
            return [k for k in prior[u] if k < 3][-1]

        x = previous(c)
        leaf_doors = tuple(previous(i) for i in L)
        assert links[L[x]][leaf_doors[x]] != c
        signs = {}
        returned = None
        keys = set()
        for order, paired, shots in arms:
            assert (tuple(order), paired) not in keys
            keys.add((tuple(order), paired))
            vacancies = empty.copy()
            hand = doors.copy()
            if order == [c]:
                assert c == 1352 and paired
                key, predicted, n_all, old = forecast(prior, L, c, links, slots)
                assert key not in predictions
                predictions[key] = predicted, n_all, old
                echo = checked_block(shots, [(c, 3)], network, hand, vacancies)
                assert echo[c] == predicted
                send = echo[c][:3]
                assert set(send) == {0, 1, 2}
                # First new receipt and next issue at each leaf identify
                # the three direct replies, including the missing ones.
                for u in L:
                    assert echo[u][0] == slots[u, c] and echo[u][1] < 3
                returned = tuple(
                    sorted(
                        (i for i, u in enumerate(L) if links[u][echo[u][1]] == c),
                        key=lambda i: slots[c, L[i]],
                    )
                )
                n = len(returned)
                assert echo[c][3 : 3 + n] == [slots[c, L[i]] for i in returned]
                assert len(echo[c]) == 3 + n or echo[c][3 + n] < 3
                if n == 3:
                    assert returned.index(L.index(1239)) == (2 if rev else 0)
                continue
            batches = (
                [(u, 2) for u in order]
                if paired
                else [(u, 1) for u in order for _ in range(2)]
            )
            w = checked_block(shots, batches, network, hand, vacancies)
            cyclic = order[1] == L[(L.index(order[0]) + 1) % 3]
            code = tuple(int(w[u][0] >= 3) for u in order)
            prediction = ((0, 1, 1), (0, 0, 1), (0, 0, 0))[order.index(L[x])]
            if extra:
                assert counts(w, 1338)[1] > 1
                control["leak tested"] += 1
                if cyclic:
                    control["leak misses"] += int(code != prediction)
                continue
            assert not vacancies
            assert all(counts(w, u) == (3, 1) for u in L)
            assert counts(w, c) == (3, 3) and w[c][0] >= 3
            assert all(hand[u] == doors[u] for u in four)
            if cyclic:
                assert code == prediction
                assert signs.setdefault(order[2], code[2]) == code[2]
                control["wrong label"] += int(code[1] != (order[1] == L[x]))
            else:
                control["reverse misses"] += int(code != prediction)
        if c == 1225:
            assert keys == set(product(permutations(L), (True, False)))
        else:
            assert keys == {(tuple(L[i:] + L[:i]), True) for i in range(3)} | {
                ((c,), True)
            }
        if not extra:
            assert tuple(1 - signs[u] for u in L) == tuple(int(u == L[x]) for u in L)
            data.append((x, leaf_doors, tuple(signs[u] for u in L) + (1,), returned))
    assert len(cases) == (108 if c == 1225 else 54)
    if c == 1225:
        assert control == {
            "wrong label": 216,
            "reverse misses": 144,
            "leak tested": 648,
            "leak misses": 84,
        }
    else:
        assert control == {"wrong label": 108}
        echoes_check(data)
        check_predictions(predictions, rev)
        selection_control(data)
    test_geometry(data)
    print(c, "reverse intake", rev, "all three cuts tested", dict(control))


def check():
    _, links, initial, _, _ = run_path(str(HERE / "radial.py"))["read"]()
    for c, (name, digest) in PLANS.items():
        assert sha256((HERE / (name + "_PLAN.md")).read_bytes()).hexdigest() == digest
        raw = decompress((HERE / (name.lower() + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == ARCHIVES[c]
        for rev, (flag, rows) in zip((False, True), json.loads(raw), strict=True):
            assert flag == rev
            panel_check(c, rev, rows, links, initial)
    print("Section coefficient", 8 * sqrt(2) * log(1.5))
    print("Closed coefficient", 8 * log(1.5) / (1 + 1 / sqrt(2)))
    print(
        "1352 complete returns predicted at both priorities. Tilt excluded from the cut family."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
