"""Directed paths measured in passive books, with three independent clock choices."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import prod
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PASS = run_path(str(HERE / "passive.py"))
B = PASS["B"]
PLAN = PASS["F"]
W = B["W"]
DOC = HERE / "paths.json.gz"
LEAVES = (33, 7, 65)


def roles(gate):
    j = LEAVES.index(gate)
    return {0: 0, **{u: LEAVES[(i + j) % 3] for i, u in enumerate(LEAVES)}}


def orders(gate, control=False):
    panel, move, routes, states, last = B["Q"]["census"]()
    homes = panel["sites"]
    f = roles(gate)
    back = {u: panel["doors"][str(u)].index(0) for u in LEAVES}
    stops = []
    prefix = []
    use = Counter()
    here = B["U"]
    cases = [((2, 2, h, k), (7, 0) if h else (0, 7)) for h in (0, 1) for k in (0, 1)]
    if control:
        cases = [
            ((0, 2, 0, 2), (0, 33)),
            ((0, 2, 1, 0), (0, 33)),
            ((2, 2, 0, 0), (7, 65)),
            ((2, 2, 2, 0), (65, 33)),
        ]
    for reverse in (False, True):
        for digits, buyers in cases:
            target = {0: (digits[0] + LEAVES.index(gate)) % 3}
            for u, d in zip(homes[1:], digits[1:], strict=True):
                target[f[u]] = (d - back[u] + back[f[u]]) % 3
            goal = tuple(target[u] for u in homes)
            steps = PLAN["prefix_to"](here, move, goal)
            stops.append(len(prefix) + len(steps))
            pair = [f[i] for i in (buyers[::-1] if reverse else buyers)]
            for u in steps + pair:
                use[here, u] += 1
                prefix.append(u)
                here = move[here][u]
    scale = max(use.values()) + 1
    base = PLAN["cycle"](move, states, prefix, [scale] * 4)
    counts, _, _ = PLAN["analyze"](base, move, routes, last)
    assert len(counts) == 216 and set(counts.values()) == {scale}
    out = [base]
    for group in (
        [stops[i : i + 2] for i in range(0, 8, 2)]
        if control
        else (stops[:4], stops[4:])
    ):
        arm = base.copy()
        for k in group:
            arm[k], arm[k + 1] = arm[k + 1], arm[k]
        out.append(arm)
    return out, stops


def acquire(control=False):
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    archive = [
        [bank["acquire"]([*bank["F"]["WARM"], *p, *p]) for p in orders(g, control)[0]]
        for g in LEAVES
    ]
    return json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()


DIGEST = (
    "fef9cd6dfadf910e088bc736e5cc62f3b8cf57bcefe9a3c9e67ccd8cffbaeb0d",
    "5673aa6e132de0835366bb67b4f21fb7005e3654ff1c4fc0a799d00ba0c6b8da",
)


def work_matrix(panel, states):
    """Use work per unit at all four homes, including the buyer."""
    data = W["AREA"]["load"](W["REC"] / "work_area/books.json.gz")["2026/1"]
    sites = panel["sites"]
    values = {}
    for s in sorted(states):
        bids = data["".join(map(str, s))]["18"]
        W["ruler"](panel, s, bids, 18)
        for b, tapes in zip(sites, bids, strict=True):
            for u in sites:
                x = bytes.fromhex(tapes["words"][str(u)])
                v = F(sum(t < 3 for t in x), 54)
                assert values.setdefault((u, b), v) == v
    for u in sites:
        for b in sites:
            assert 3 * values[u, b] - sum(
                values.get((j, b), 0) for j in panel["doors"][str(u)]
            ) == int(u == b)
            assert values[u, b] == values[b, u]
    return values


def det(rows):
    if not rows:
        return 1
    return sum(
        (-1) ** i * x * det([r[:i] + r[i + 1 :] for r in rows[1:]])
        for i, x in enumerate(rows[0])
    )


def count(panel, G, path):
    first = {}
    for u, d in path:
        first.setdefault(u, panel["doors"][str(u)][(d - 1) % 3])
    kernel = [[G[u, b] - G.get((v, b), 0) for b in first] for u, v in first.items()]
    return 54 * det(kernel)


def census(panel, _move, routes, states, last):
    G = work_matrix(panel, states)
    paths = Counter(routes[s, u][0] for s in states for u in panel["sites"])
    assert len(paths) == 51
    for p, m in paths.items():
        assert count(panel, G, p) == m
        first = {}
        for u, d in p:
            first.setdefault(u, (d - 1) % 3)
        assert m == sum(
            all(last[s][panel["sites"].index(u)] == d for u, d in first.items())
            for s in states
        )
    assert Counter(paths.values()) == {1: 15, 2: 15, 3: 6, 6: 9, 12: 3, 21: 3}
    assert set(Counter(p[-1] for p in paths.elements()).values()) == {36}
    return G, paths


def read(panel, bank):
    # Disclose four signed books only. Known warm-up determines their offsets.
    warm = PASS["LOC"]["R"]["book"](PASS["LOC"]["R"]["WARM"])["books"]
    data = []
    for a, b in zip(warm, bank["books"], strict=True):
        assert b.startswith(a)
        word = b[len(a) :]
        h = len(word) // 2
        assert h % 2 == 0 and word[:h] == word[h:]
        data.append(word)
    paths = PASS["read_paths"](panel, data)
    periods = {}
    times = {}
    for u, s in zip(panel["sites"], data, strict=True):
        word = bytes.fromhex(s)
        periods[u] = sum(x >= 3 for x in word[: len(word) // 2])
        c = n = 0
        for x in word:
            if x >= 3:
                c += 1
            else:
                n += 1
                times[u, n] = c
    # Each terminal list is ordered locally. No ordering across clocks.
    dates = defaultdict(list)
    totals = Counter()
    for key, p in sorted(paths.items()):
        assert key[0] == p[-1][0]
        dates[p].append(times[key])
        dates[p[-1]].append(times[key])
        totals[p] += 1
    assert all(x % 2 == 0 for x in totals.values())
    return Counter({p: n // 2 for p, n in totals.items()}), dates, periods


def margins(hist):
    buyer_exit, buyer_work, exit_work = Counter(), Counter(), Counter()
    for p, m in hist.items():
        b = p[0][0]
        e = p[-1]
        buyer_exit[b, e] += m
        for u, d in p:
            buyer_work[b, u] += m
            exit_work[e, u] += m
    return buyer_exit, buyer_work, exit_work


def clock_measurement(hist, dates, ticks, G, scale, fixed=True):
    for p, m in hist.items():
        e = p[-1]
        period = ticks[e[0]]
        interval = W["M"]["mean_return"](dates[p], period)
        unit = W["M"]["mean_return"](dates[e], period)
        assert interval / unit == F(36 * scale, m)
    if fixed:
        for (b, u), n in margins(hist)[1].items():
            assert G[u, b] == F(n, 3 * scale * 54)


def sweep(p):
    leaves = [LEAVES.index(u) for u, d in p if u]
    return sum((0, 1, -1)[(y - x) % 3] for x, y in zip(leaves, leaves[1:]))


def column(gate, side, t):
    a = roles(gate)

    def outlet(i):
        return (i, 0 if i == 65 else 2)

    h = outlet(a[7])
    stem = (0, LEAVES.index(gate))
    detour = ((0, LEAVES.index(a[65])), outlet(a[65]))
    ending = (stem, (gate, (outlet(gate)[1] + side) % 3))
    return (ending, detour + ending, (h,) + ending, (h,) + detour + ending)[t]


def variation(gate):
    return Counter(
        {
            column(gate, j, t): s * v
            for j, s in ((1, 1), (2, -1))
            for t, v in enumerate((1, -1, -1, 1))
        }
    )


def rank(rows):
    pivots = {}
    for v in rows:
        row = list(map(F, v))
        for k, el in enumerate(row):
            if not el:
                continue
            if k not in pivots:
                pivots[k] = [x / el for x in row]
                break
            row[:] = [x - el * y for x, y in zip(row, pivots[k], strict=True)]
    return len(pivots)


def certify(paths):
    trials = [margins({p: 1}) for p in paths]
    rows = []
    for k in (0, 2, 1):
        for pair in margins(paths)[k]:
            rows.append([t[k][pair] for t in trials])
    assert rank(rows) == 48
    for g in LEAVES:
        v = variation(g)
        assert all(all(x == 0 for x in table.values()) for table in margins(v))
        for j in (1, 2):
            seq = [column(g, j, i) for i in range(4)]
            assert [paths[p] for p in seq] == [6, 2, 2, 1]
            assert list(map(sweep, seq)) == [0, 1, -1, 2]
        rows.append([int(p == column(g, 1, 0)) for p in paths])
    assert rank(rows) == 51
    print("51 paths. Pairwise rank 48. Three extra counts complete the table.")


def flag(p):
    return int(len(p) == 1), int(len(p) == 5 and p[0][0] == p[-1][0])


def correction(paths):
    # At fixed purchases per source and issues per home, each outlet has
    # one free direction on the second door and three on the first door.
    for e in {p[-1] for p in paths}:
        first = e == column(e[0], 1, 0)[-1]
        subset = [p for p in paths if p[-1] == e]
        trials = [margins({p: 1}) for p in subset]
        rows = []
        for k in (0, 2):
            for pair in margins(paths)[k]:
                rows.append([t[k][pair] for t in trials])
        assert len(subset) - rank(rows) == (3 if first else 1)
        if first:
            extended = rows + [[flag(p)[k] for p in subset] for k in (0, 1)]
            assert len(subset) - rank(extended) == 1
        # Equivalently the three multiplicative identities, in prime factors.
        for prime in (2, 3, 7):

            def exponent(m):
                return sum(m % prime**i == 0 for i in range(1, 6))

            def residual(p):
                a, b = flag(p)
                return (
                    2 * exponent(paths[p])
                    - exponent(3) * (sweep(p) + b)
                    + exponent(2) * (sweep(p) + b - 2 * a)
                )

            assert rank(rows + [[residual(p) for p in subset]]) == rank(rows)
    print("Outlet ranks and all three prime exponents agree.")


def change(base, hist, gate, t, control):
    delta = hist.copy()
    delta.subtract(base)
    assert [x == y for x, y in zip(margins(base), margins(hist), strict=True)] == [
        True,
        not control,
        True,
    ]
    if not control:
        assert all(delta[p] == (1 - 2 * t) * variation(gate)[p] for p in base)
    for e in {p[-1] for p in base}:
        terms = [p for p in base if p[-1] == e and delta[p]]
        first = e == column(gate, 1, 0)[-1]
        if e[0] != gate or (control and not first):
            assert not terms
            continue
        assert len(terms) == 4 and {delta[p] for p in terms} == {-1, 1}
        turns = sum(delta[p] * sweep(p) for p in terms)
        flags = tuple(sum(delta[p] * flag(p)[k] for p in terms) for k in (0, 1))
        if control:
            sign = 1 if t < 2 else -1
            assert flags == ((sign, 0) if t % 2 == 0 else (0, sign))
            assert turns == (0 if t % 2 == 0 else -3 * sign)
        else:
            assert flags == (0, 0) and turns == (2 if first else -2) * (1 - 2 * t)
        # Multiplicative check, counts scaled by a common factor which cancels.
        odds = prod(F(base[p]) ** delta[p] for p in terms)
        assert odds**2 == F(3, 2) ** (turns + flags[1]) * F(2) ** (2 * flags[0])


def check():
    panel, *args = B["Q"]["census"]()
    G, paths = census(panel, *args)
    certify(paths)
    correction(paths)
    for control, dst in enumerate((DOC, DOC.with_name("returns.json.gz"))):
        raw = gzip.decompress(dst.read_bytes())
        assert sha256(raw).hexdigest() == DIGEST[control]
        if sys.argv[1:]:
            assert acquire(bool(control)) == raw
        for g, banks in zip(LEAVES, json.loads(raw), strict=True):
            plans, stops = orders(g, bool(control))
            assert len(banks) == len(plans) == (5 if control else 3)
            if g == 33 and not control:
                assert stops == [4, 10, 15, 21, 26, 32, 37, 43]
            base, *rest = [read(panel, b) for b in banks]
            scale = len(plans[0]) // 216
            assert base[0] == {p: scale * n for p, n in paths.items()}
            clock_measurement(*base, G, scale)
            for t, result in enumerate(rest):
                hist, dates, ticks = result
                assert set(hist) == set(paths)
                assert ticks == base[2]
                clock_measurement(*result, G, scale, fixed=not control)
                if not control:
                    bank = banks[t + 1]
                    assert bank["books"][1:] == banks[0]["books"][1:]
                    assert bank["books"][0] != banks[0]["books"][0]

                    def local(b):
                        return [x for x in b["funding"] if x[0] != 0]

                    assert local(bank) == local(banks[0])
                change(base[0], hist, g, t, control)
            # Compare the laboratory schedules only after the passive read.
            for j, (p, b) in enumerate(zip(plans, banks, strict=True)):
                rows = list(W["G"]["routes"](panel, b))[6:]
                assert [v[0] for v, _, _ in rows] == p + p
                endings = [e for _, e, _ in rows]
                if j == 0:
                    reference = endings
                if not control:
                    assert endings == reference
            print(
                g,
                "return controls" if control else "fixed work",
                len(banks),
                "banks,",
                36 * scale,
                "marks per outlet per cycle",
            )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire to repeat 24 native runs.")
    check()
