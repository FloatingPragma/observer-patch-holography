"""Finite checks for the signed Hinge selection argument in PROOF.md.

Run from the repository root with python -m model.candidate_laws.hinge.selection.certificate.
No random inputs. Each request name comes from the public integer update.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product

from .. import memory
from ..signed_service import PATCH, block


SIGNS = (1, -1)
MENUS = [(k, x + y) for k, x, y in product("TUD", "XYZ", "XYZ")] + [("F", "YZ")]
IDENTITY = "I" * len(PATCH)
WEAK = "XZIII"
HELPER = "IIIXI"


def programs():
    """Group the four scheduled blocks by menu and align permuted answers."""
    catalog = defaultdict(dict)
    for t in range(4):
        trials = []
        for cmd in block(t):
            if cmd.reset:
                trials.append([])
            trials[-1].append(cmd.query())
        assert len(trials) == 56
        for j, trial in enumerate(trials):
            menu = MENUS[j // 2]
            index = list(range(len(trial)))
            if menu[0] == "D":
                assert trial.count(HELPER) == 1
                index.insert(7, index.pop(trial.index(HELPER)))
            if j % 2:
                index[-2:] = index[-2:][::-1]
            canonical = tuple(trial[i] for i in index)
            if catalog[menu]:
                assert canonical == next(iter(catalog[menu]))
            catalog[menu][tuple(trial)] = tuple(index)
    assert sum(map(len, catalog.values())) == 80
    return catalog


def collect(catalog):
    """Run the official memory update down each distinct prefix, stopping before the last reply."""
    trie = {}
    for seqs in catalog.values():
        for seq in seqs:
            node = trie
            for query in seq:
                node = node.setdefault(query, {})
    labels = {}

    def walk(node, state, prefix, answers):
        for query, children in node.items():
            ops = prefix + (query,)
            labels[ops, answers] = memory.reading(state, query)
            if children:
                for sign in SIGNS:
                    post = memory.check(state, query, sign)
                    assert post[IDENTITY] > 0
                    walk(children, post, ops, answers + (sign,))

    walk(trie, memory.blank(len(PATCH)), (), ())
    assert len(labels) == 70906
    return labels


def rows(catalog, labels):
    table = {}
    for menu, seqs in catalog.items():
        seq = next(iter(seqs))
        pre = seq[:-2]
        other = pre + seq[-2:][::-1]
        for signs in product(SIGNS, repeat=len(pre)):
            row = [labels[seq[:-1], signs], labels[other[:-1], signs]]
            row.extend(labels[order, signs + (v,)] for order in (seq, other) for v in SIGNS)
            table[menu, signs] = tuple(row)
    return table


def signed(meter, name):
    return meter[abs(name)] * (1 if name >= 0 else -1)


def identities(row):
    """The two marginal and four joint residuals per order comparison."""
    a, b, u, v, r, t = row

    def marginal(x, y, z, w):
        return (1 + x) * z + (1 - x) * w - 2 * y

    yield (a, b, u, v), marginal
    yield (b, a, r, t), marginal
    for i, j in product(SIGNS, repeat=2):

        def cell(x, y, z, w, i=i, j=j):
            return (1 + i * x) * (1 + j * z) - (1 + j * y) * (1 + i * w)

        yield (a, b, u if i == 1 else v, r if j == 1 else t), cell


def solve(table, c, s):
    """Start from a Lean root. Determine further names by linear equations only."""
    meter = {F(0): F(0), F(1): F(1), F(3, 5): c, F(4, 5): s}
    equations = [eq for row in sorted(set(table.values())) for eq in identities(row)]
    while True:
        start = len(meter)
        for params, rule in equations:
            unknown = {abs(x) for x in params} - meter.keys()
            if not unknown:
                assert rule(*(signed(meter, x) for x in params)) == 0
            elif len(unknown) == 1:
                (name,) = unknown

                def residual(v):
                    trial = {**meter, name: F(v)}
                    return rule(*(signed(trial, x) for x in params))

                z, positive, negative = map(residual, (0, 1, -1))
                # These polynomials have degree at most two.
                if positive + negative == 2 * z and positive != z:
                    meter[name] = z / (z - positive)
                    assert abs(meter[name]) <= 1
        if len(meter) == start:
            break
    assert {abs(x) for row in table.values() for x in row} <= meter.keys()
    # The delayed helper is the one further sharp name.
    assert F(64, 125) not in meter
    meter[F(64, 125)] = s**3
    return meter, {F(0): F(0), F(16, 25): s**3}


def verify_names(catalog, labels, table):
    """Check the hypotheses used for the two scalar reductions and the missing-arm bound."""
    t = (1, 1, 1, -1, 1, 1)
    samples = {
        ("T", "ZX"): ("9/25", "0", "8/17", "-1", "1", "-7/25"),
        ("T", "ZY"): ("9/25", "3/5", "15/17", "0", "3/5", "-3/5"),
        ("T", "YY"): ("12/25", "3/5", "35/37", "-5/13", "4/5", "-4/5"),
        ("U", "XY"): ("16/25", "9/25", "9/41", "1", "8/17", "1"),
        ("U", "XZ"): ("16/25", "4/5", "40/41", "0", "4/5", "-4/5"),
        ("D", "XZ"): ("20/21", "20/21", "40/41", "0", "40/41", "0"),
        ("D", "YY"): ("5/21", "5/21", "5/13", "0", "5/13", "0"),
        ("D", "XY"): ("20/21", "5/21", "9/41", "1", "12/13", "1"),
    }
    for menu, entries in samples.items():
        n = len(next(iter(catalog[menu]))) - 2
        assert table[menu, t if menu[0] == "T" else (1,) * n] == tuple(map(F, entries))
    for (menu, pre), (a, b, u, v, r, z) in table.items():
        kind, pair = menu
        seq = next(iter(catalog[menu]))
        for k in range(len(pre)):
            name = labels[seq[: k + 1], pre[:k]]
            if kind in "DF" and k == 8:
                assert seq[k] == WEAK and abs(name) == F(16, 25)
            else:
                assert name == 0
        if kind == "U" and pair[0] == "X":
            assert abs(a) == F(16, 25)
        if kind == "U" and pair[1] == "Z":
            assert abs(b) == F(4, 5)
        if menu == ("T", "ZX"):
            assert b == 0 and abs(a) == F(9, 25)
            assert (r, z) in [(1, F(-7, 25)), (-1, F(7, 25)), (F(-7, 25), 1), (F(7, 25), -1)]
        if menu == ("T", "ZY"):
            assert (pre[4] * b, pre[4] * pre[0] * r, -pre[4] * pre[0] * z) == (F(3, 5),) * 3
        if menu == ("U", "XZ"):
            assert (pre[1] * pre[2] * pre[3] * pre[4] * b, pre[5] * r, -pre[5] * z) == (F(4, 5),) * 3

    early, _, delay = tuple(catalog["D", "XZ"])[::2]
    prefix = (1,) * 7
    assert early[7:9] == (HELPER, WEAK) and delay[7:10] == (WEAK, "XIIII", HELPER)
    assert labels[early[:8], prefix] == labels[delay[:8], prefix] == 0
    assert labels[delay[:9], prefix + (1,)] == F(4, 5)
    for sign in SIGNS:
        assert labels[early[:9], prefix + (sign,)] == labels[delay[:10], prefix + (1, sign)] == sign * F(16, 25)


def check_laws(catalog, labels, meters):
    """All sign assignments including zero-probability final cells, aligned by event."""
    pairs = {}
    count = 0
    for menu, seqs in catalog.items():
        base = None
        for seq, permutation in seqs.items():
            outcomes = {}

            def visit(pre, a, b):
                if len(pre) == len(seq):
                    outcomes[tuple(pre[i] for i in permutation)] = (a, b)
                    return
                ops = seq[: len(pre) + 1]
                name = labels[ops, pre]
                weak = ops[-1].count("I") == 3
                x, y = (signed(pair[weak], name) for pair in meters)
                assert x == name * (F(4, 5) if weak else 1)
                for i in SIGNS:
                    visit(pre + (i,), a * (1 + i * x) / 2, b * (1 + i * y) / 2)

            visit((), F(1), F(1))
            count += len(outcomes)
            if base is None:
                base = outcomes
                assert tuple(map(sum, zip(*base.values()))) == (1, 1)
            else:
                assert base == outcomes
        pairs[menu] = base
    assert count == 111616
    return pairs


@cache
def log_bounds(p):
    """Rational enclosure of -log(p), including the omitted positive tail."""
    assert 0 < p <= 1
    if p < F(1, 2):
        a, b = log_bounds(2 * p)
        x, y = log_bounds(F(1, 2))
        return a + x, b + y
    z = (1 - p) / (1 + p)
    partial = 2 * sum(z**k / k for k in range(1, 32, 2))
    return partial, partial + 2 * z**33 / (33 * (1 - z * z))


def entropy(weights):
    masses = Counter(weights)
    assert sum(p * n for p, n in masses.items()) == 1
    a, b = log_bounds(F(1, 2))
    terms = [(p * n, log_bounds(p)) for p, n in masses.items() if p]
    lower = sum(m * lo for m, (lo, _) in terms) / b
    upper = sum(m * hi for m, (_, hi) in terms) / a
    # Bound the size of later rational sums, rounding each endpoint outwards.
    scale = 10**12
    return F(int(lower * scale), scale), F(int(upper * scale) + 1, scale)


def marginal(rows, positions):
    probs = defaultdict(F)
    for bits, weight in rows.items():
        probs[tuple(bits[k] for k in positions)] += weight
    return probs


def prices(pairs):
    """Entropies of the two complete books and the helper who sees F."""
    totals = []
    for mixture in (F(0), F(1), F(1, 2)):
        center = [F(0), F(0)]
        for (kind, pair), paths in pairs.items():
            law = {bits: (1 - mixture) * a + mixture * b for bits, (a, b) in paths.items()}
            lo, hi = entropy(law.values())
            fixed = {"T": 6, "U": 6, "D": 8, "F": 10}[kind]
            center[0] += lo - fixed
            center[1] += hi - fixed
            if kind in "DF":
                assert set(marginal(law, [2, 3, 4]).values()) == {F(1, 8)}
            if kind != "T":
                start = 2 if kind == "U" else 5
                assert set(marginal(law, range(start, start + 3)).values()) == {F(1, 8)}
            if (kind, pair) == ("U", "XZ"):
                extra = [2 * (lo - fixed), 2 * (hi - fixed)]
            if kind == "F":
                assert set(marginal(law, [-4, -3]).values()) == {F(1, 4)}
                helper = [x - 2 for x in entropy(marginal(law, [-4, -3, -2, -1]).values())]
        total = [2 * x + y for x, y in zip(center, helper)]
        assert total[1] - total[0] < F(1, 10**8)
        totals.append((total, extra))
        print(
            f"Rival fraction {mixture}: hub {float(center[0]):.6f}, helper 5 {float(helper[0]):.6f}, sum {float(total[0]):.6f}"
        )
    (best, a), (rival, b), (mix, _) = totals
    assert best[0] > 100 and best[0] > rival[1] and mix[0] > best[1]
    for copies in (3, 4):
        low = best[0] - rival[1] + copies * (a[0] - b[1])
        high = best[1] - rival[0] + copies * (a[1] - b[0])
        assert low > 0 if copies == 3 else high < 0
        print(f"{copies} extra U.XZ comparisons: {float(low):+.6f} bits")


def last_answer_control(pairs):
    """An order-preserving T.YY reply with extra access to the public past."""
    a, b = F(12, 25), F(3, 5)

    def table(r):
        return {(i, j): (1 + i * a + j * b + i * j * r) / 4 for i, j in product(SIGNS, repeat=2)}

    before = table(F(4, 5))
    after = table(F(84, 125))
    for signs, (p, _) in pairs["T", "YY"].items():
        d, e, f, x, y, _, u, v = signs
        assert before[-d * e * f * x * u, y * v] == 64 * p
    assert min(before.values()) > 0 and min(after.values()) > 0
    for pos in (0, 1):
        assert marginal(before, [pos]) == marginal(after, [pos])
    gain = 2 * (entropy(after.values())[0] - entropy(before.values())[1])
    assert gain > 0
    print(f"T.YY last answer control: {float(gain):+.6f} bits")


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    catalog = programs()
    labels = collect(catalog)
    table = rows(catalog, labels)
    verify_names(catalog, labels, table)
    meters = [solve(table, *root) for root in ((F(3, 5), F(4, 5)), (F(-1), F(0)))]
    pairs = check_laws(catalog, labels, meters)
    print("Verified 80 schedules, 70,906 requests and 111,616 complete words.")
    prices(pairs)
    last_answer_control(pairs)


if __name__ == "__main__":
    main()
