"""Certify which receipt distributions determine all the others."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

A = run_path(str(Path(__file__).resolve().with_name("read.py")))
D = A["D"]
SHARP = "D000 D100 D010 D110 D020 D210 D111".split()
GENERAL = """A000 A002 A020 A210 A211 B001 B200 B222 C010 C011 C100 C202 C220
D001 D012 D021 D102 D111 D202 D210 D211 D222""".split()
# A 21-setting cover would have to take one setting per entry.
PACK = (
    50,
    52,
    66,
    71,
    85,
    86,
    101,
    102,
    121,
    127,
    179,
    181,
    197,
    226,
    248,
    254,
    325,
    337,
    359,
    450,
    455,
)
TRIALS = range(512)


def sign(x):
    return (-1) ** (x.bit_count() % 2)


def lift(x):
    return D["lift"](x & 7, x >> 3 & 7, x >> 6 & 1, x >> 7 & 1, x >> 8)


def response(native, label, cfg):
    i = "ABCD".index(label[0])
    hidden = [j for j in range(4) if j != i]
    selected = (
        native[j, cfg[j], int(k == 2), int(k != 0)]
        for j, k in zip(hidden, map(int, label[1:]), strict=True)
    )
    return sum(b << j for j, b in enumerate((*cfg[i], *selected)))


def projections(native):
    """Obtain the linear maps from the archive. Check every column."""
    words, maps = {}, {}
    for a, b, c, d in product("ABCD", "012", "012", "012"):
        key = a + b + c + d
        table = [response(native, key, lift(x)) for x in TRIALS]
        words[key] = table
        coeff = [
            sum(((table[1 << j] >> k) & 1) << j for j in range(9)) for k in range(6)
        ]
        assert all(
            w == sum(((h & x).bit_count() % 2) << k for k, h in enumerate(coeff))
            for x, w in enumerate(table)
        )
        spans = {0: 0}
        for k, h in enumerate(coeff):
            spans.update({t ^ h: u | (1 << k) for t, u in spans.items()})
        assert len(spans) == 64
        maps[key] = spans
    return words, maps


def independent(columns):
    """Full rank modulo three proves full rank over the reals."""
    basis = {}
    for r in columns:
        for j in range(len(r)):
            if r[j]:
                if j not in basis:
                    basis[j] = [(x * r[j]) % 3 for x in r]
                    break
                r = [(x - r[j] * y) % 3 for x, y in zip(r, basis[j], strict=True)]
        else:
            return False
    return True


def sharp(axis, negative, books, words, maps):
    # Certainty on the pole turns product s into split moment s xor axis.
    means = {}
    for k, counts in books.items():
        (h,) = maps[k].keys() & set(range(56, 64))
        means[(h - 56) ^ axis] = (
            sum(n * sign(w & maps[k][h]) for w, n in counts.items()) * (-1) ** negative
        )
    (missing,) = set(range(8)) - means.keys()
    assert missing == 6 ^ axis and means[0] == sum(books[SHARP[0]].values())
    # Inverse sign transform before the missing coefficient. Nonnegative
    # masses supply lower and upper limits on that coefficient.
    const = [sum(n * sign(s & v) for s, n in means.items()) for v in range(8)]
    low = max(-x for v, x in enumerate(const) if sign(missing & v) == 1)
    high = min(x for v, x in enumerate(const) if sign(missing & v) == -1)
    assert low == high
    support = [v for v, x in enumerate(const) if x + low * sign(missing & v) > 0]
    assert support == [1, 2, 5, 6, 7]
    for orders in range(8):
        trials = [
            x
            for x in TRIALS
            if x & 7 in support
            and sign(x & 56) * sign(x & axis) == (-1) ** negative
            and words["D000"][x] & 7 == orders
        ]
        assert len(trials) == 20
        columns = [
            [int(words[k][x] == w) for k in SHARP for w in range(orders, 64, 8)]
            for x in trials
        ]
        assert independent(columns)

    # Every possible omitted pair admits an alternative. We use weights
    # in units of one census count and transform into the sharp sign frame.
    masses = [(x + low * sign(missing & v)) // 8 for v, x in enumerate(const)]
    for h, k in combinations(range(8), 2):
        for a, b in ((1, -1), (-1, 1), (1, 1), (-1, 0), (0, -1)):
            alt = [
                m + a * sign(v & (h ^ axis)) + b * sign(v & (k ^ axis))
                for v, m in enumerate(masses)
            ]
            if sum(map(abs, alt)) <= sum(masses):
                break
        else:
            raise AssertionError((axis, h, k))
        changed = {
            s
            for s in range(8)
            if sum((alt[v] - masses[v]) * sign(v & (s ^ axis)) for v in range(8))
        }
        assert changed and changed <= {h, k}


def minimum(maps):
    available = set().union(*maps.values())
    assert (
        len(available) == 442 and set().union(*(maps[k] for k in GENERAL)) == available
    )
    options = {h: {k for k, span in maps.items() if h in span} for h in available}
    assert len(set(PACK)) == 21 and set(PACK) <= available
    assert all(len(set(PACK) & span.keys()) == 1 for span in maps.values())

    def count(uncovered, allowed):
        assert uncovered  # A 21-setting cover would reach the empty set.
        h = min(uncovered, key=lambda t: (len(options[t] & allowed), t))
        nodes = 1
        for k in sorted(options[h] & allowed):
            (group,) = set(PACK) & maps[k].keys()
            nodes += count(uncovered - maps[k].keys(), allowed - options[group])
        return nodes

    print(
        "442 accessible sign products. No 21-setting cover.",
        count(available, set(maps)),
        "nodes.",
    )


def phase(negative, source, words, maps):
    # T can have full support, although the supplied census is sparse.
    signed = (0, 2, 5, 0, 0, -4, -1, 2)
    full = [
        1 + 8 * max(0, (-1) ** negative * sign(x & 56) * signed[x & 7]) for x in TRIALS
    ]
    assert min(full) == 1 and sum(full) == 4096 and len(source) == 512
    moments = {}
    for k in GENERAL:
        counts = Counter(words[k][x] for x in source)
        for h, mask in maps[k].items():
            val = sum(n * sign(mask & w) for w, n in counts.items())
            assert moments.setdefault(h, val) == val
    for k, span in maps.items():
        counts = Counter(words[k][x] for x in source)
        rival = Counter()
        for x, n in enumerate(full):
            rival[words[k][x]] += n
        for w in range(64):
            assert (
                sum(moments[h] * sign(mask & w) for h, mask in span.items())
                == 64 * counts[w]
            )
            assert rival[w] == 8 * counts[w]
    assert 62 not in set().union(*(maps[k] for k in SHARP))
    base = sum(sign(62 & x) * full[x] for x in TRIALS)
    assert base == (-1) ** negative * 512
    alt = [n + sign(62 & x) for x, n in enumerate(full)]
    assert min(alt) >= 0 and sum(alt) == 4096
    assert sum(sign(62 & x) * alt[x] for x in TRIALS) == base + 512
    mask = maps["D011"][62]
    for weights, num in ((full, 9 - negative * 2), (alt, 10 - negative * 2)):
        assert (
            sum(weights[x] for x in TRIALS if sign(words["D011"][x] & mask) == 1)
            == num * 256
        )
    for k in SHARP:
        counts = Counter()
        for x in TRIALS:
            counts[words[k][x]] += alt[x] - full[x]
        assert not any(counts.values())


def main():
    native, _ = A["archive"]()
    words, maps = projections(native)
    minimum(maps)
    inverse = {lift(x): x for x in TRIALS}
    assert len(inverse) == 512
    for axis, neg in product(D["AXES"], (0, 1)):
        source = [inverse[c] for c in D["enroll"](axis, neg)]
        if axis == "T":
            phase(neg, source, words, maps)
        else:
            books = {k: Counter(words[k][x] for x in source) for k in SHARP}
            sharp(axis, neg, books, words, maps)
    print("Ten sharp preparations uniquely determined by seven settings.")
    print("Both T signs predicted from 22. Two different T sources agree on all 108.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
