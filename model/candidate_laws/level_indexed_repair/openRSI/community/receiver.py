"""Which questions can R answer from its own receipts in one release?"""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from operator import or_
from pathlib import Path
from runpy import run_path

LAW = Path(__file__).resolve().parents[2]
RELEASE = (
    LAW
    / "experiments/particle_identification/joint/field_probe_x/reversible_command"
    / "continuation/lattice/same_clock/peer/choice/trine/quarter/letters/release"
)
OPEN = run_path(str(RELEASE / "check_opening.py"))
C, R = OPEN["C"], OPEN["R"]
Q = R["Q"]
SIGNS = tuple(product((1, -1), repeat=2))
TICKETS = tuple(product(range(8), repeat=2))
POLES = [list(Q["enroll"](k, minus)) for k in (0, 4) for minus in (False, True)]


def read(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def prefix(words, pages, home, indices, t, marks=()):
    end = indices[t - 1] + 1
    return (
        words[home][:end],
        tuple(tuple(sorted(pages[home, k].items())) for k in range(end)),
        tuple(marks[:t]),
    )


def decode(view, late, date):
    """No ticket, J book, private sign or off-site timing enters here."""
    word, history, marks = view
    ins = C["indices"](word)
    t = len(ins)
    a = C["sign"](word[ins[0]])
    if t == 1:
        return (a,)
    page = dict(history[ins[1]]).get(3)
    ab = 1 if word[ins[1]] // 8 == 3 or not page else -1
    b = ab * a
    z = m = None
    if a == b == -1 and t >= late:
        z = 1 if 3 in dict(history[ins[late - 1]]) else -1
    if t >= date:
        m = ab * (-1) ** marks[date - 1]
    return a, b, z, m


def check_partition(groups, key, view):
    assert groups.setdefault(key, view) == view


def two_probes(partition, expected):
    p, q = [Counter(partition[k] for k in pole) for pole in POLES[::2]]
    pairs = [(p[r], q[r]) for r in set(partition.values())]
    assert p.total() == q.total() == 32
    assert all(isqrt(a * b) ** 2 == a * b for a, b in pairs)
    assert sum(isqrt(a * b) for a, b in pairs) == expected
    if expected != 14:
        return
    assert Counter(pairs) == {(6, 0): 4, (2, 8): 3, (0, 6): 1, (2, 2): 1, (0, 0): 1}
    # No binary grouping has affinity below 1/2. Square twice using
    # nonnegative quantities, keeping an exact test for equality.
    for mask in range(1 << len(pairs)):
        x = sum(a for i, (a, _) in enumerate(pairs) if mask >> i & 1)
        y = sum(b for i, (_, b) in enumerate(pairs) if mask >> i & 1)
        u, v = x * y, (32 - x) * (32 - y)
        assert 4 * u * v >= max(0, 256 - u - v) ** 2
    cell = {r: 0 if r[-1] < 0 else 1 if r[2] == -1 else 2 for r in p | q}
    assert [sum(p[r] for r, c in cell.items() if c == i) for i in range(3)] == [
        24,
        0,
        8,
    ]
    assert [sum(q[r] for r, c in cell.items() if c == i) for i in range(3)] == [
        0,
        6,
        26,
    ]
    assert 8 * 26 < 16**2
    # Is sqrt((12-x)x) + sqrt((3-x)x) above one?
    for tick, above in ((232, False), (233, True)):
        x = 16 * F(tick, 100000)
        a, b = x * (12 - x), x * (3 - x)
        assert a + b < 1 and (4 * a * b > (1 - a - b) ** 2) == above


def four_rows(data):
    expected = ((2, 6, 0, 0), (0, 0, 6, 2), (2, 0, 6, 0), (0, 6, 0, 2))
    for tickets, counts in zip(POLES, expected, strict=True):
        truth = Counter(data[k] for k in tickets)
        assert all(
            tuple(truth[a, b, z, m] for z, m in SIGNS) == counts for a, b in SIGNS
        )
        marginal = Counter(data[k][-1] for k in tickets)
        observed, fit = Counter(), Counter()
        for (a, b, z, m), count in truth.items():
            observed[a, b, z if a == b == -1 else None, m] += count
        for (a, b), m in product(SIGNS, (1, -1)):
            fit[a, b, -m if a == b == -1 else None, m] = F(marginal[m], 4)
        assert sum(abs(observed[r] - fit[r]) for r in observed.keys() | fit.keys()) == 4


# Signed changes in multiplicity of straight preparations. Final digit is the gate.
SHIFT = {
    "100": -1,
    "110": 1,
    "120": -1,
    "130": 1,
    "500": 1,
    "510": 1,
    "520": 1,
    "530": -1,
    "540": -2,
    "710": -2,
    "740": 2,
}
EARLY = {f"{v}{x}0": n for v, n in [(1, -1), (5, 1)] for x in (1, 2, 5, 6)}
EXCHANGE = {"510": -1, "550": 1, "710": 1, "750": -1}
BLIND = {"100": 1, "200": -1, "500": -1, "600": 1}


def changes(data, pool, home, books, private, receiver):
    baseline = Counter(f"{v}{x}0" for v, x in pool)

    def difference(direction, key):
        delta = Counter()
        for tag, weight in direction.items():
            delta[key(tag)] += weight
        return {k: n for k, n in delta.items() if n}

    def label(tag):
        return data[int(tag[0]), int(tag[1])]

    # Three V readers recover both original and partner signs.
    assert len(set(private.values())) == 64
    classes = Counter()
    labels = {}
    grouped = Counter()
    for tag, triple in private.items():
        split = sum((u != v) << i for i, (v, u) in enumerate(triple))
        first = sum((u < 0) << i for i, (_, u) in enumerate(triple))
        assert tag == f"{split}{first}0"
        a_same, b_same, _ = (u == v for v, u in triple)
        zplus = label(tag)[2] == 1
        assert (tag in baseline) == (split in {1, 2, 5, 6, 7} and (not a_same or zplus))
        if tag in baseline:
            size = 3 if a_same else 1 if zplus and b_same else 4
            assert baseline[tag] == size
            classes[size] += 1
            labels[tag] = size
            a, b, z, m = label(tag)
            grouped[size, a, b, z, m] += 1
    assert classes == {3: 8, 1: 8, 4: 16}
    for a, b in SIGNS:
        for size, hist in ((3, (1, 1, 0, 0)), (1, (1, 1, 0, 0)), (4, (0, 1, 2, 1))):
            assert tuple(grouped[size, a, b, z, m] for z, m in SIGNS) == hist
    # Under the reference enrollment the original signs are uniform.
    # The third split agrees with probability 1/3 at each original triple.
    joint = Counter()
    for tag, n in baseline.items():
        joint[int(tag[1]), int(tag[0]) >> 2] += n
    assert all(joint[x, 0] == 4 and joint[x, 1] == 8 for x in range(8))
    early = {77, 88} if home == 2051 else {32676905}
    for station in early:
        seen = {}
        for tag, traces in books.items():
            check_partition(seen, (int(tag[1]), int(tag[0]) >> 2), traces[station])
        assert len(seen) == 16
    for step in (SHIFT, EARLY, BLIND, EXCHANGE):
        assert sum(step.values()) == 0
        if step is SHIFT or step is EARLY:
            assert not difference(step, labels.__getitem__)
            assert sum(map(abs, step.values())) == (14 if step is SHIFT else 8)
        assert all(baseline[tag] >= abs(weight) for tag, weight in step.items())
        # All edits preserve the original triple. Only EARLY changes the pair.
        assert not difference(step, lambda tag: label(tag)[:3])
        joint = difference(step, lambda tag: label(tag)[2:])
        assert tuple(joint.get(pair, 0) for pair in SIGNS) == (
            (-2, 2, 2, -2) if step is EARLY else (0, 0, 0, 0)
        )
        changed = set()
        for h in set().union(*(books[tag].keys() for tag in step)):
            if difference(step, lambda tag: books[tag].get(h)):
                changed.add(h)
        delta = difference(step, lambda tag: receiver[tag])
        assert changed == (
            {home} if step is SHIFT else early if step is EARLY else set()
        )
        assert sum(n for (_, _, z, m), n in delta.items() if z == m) == (
            1 if step is SHIFT else 0
        )
        if step is BLIND:
            assert not difference(step, label)
            assert (
                len(
                    difference(
                        step, lambda tag: (private[tag][0][0], private[tag][2][0])
                    )
                )
                == 4
            )
        if step is EXCHANGE:
            assert not difference(step, label)
            assert all(not difference(step, lambda tag: tag[i]) for i in (0, 1))
            assert (
                sum(
                    n
                    for tag, n in step.items()
                    if label(tag)[2] == 1 and private[tag][1][0] == private[tag][1][1]
                )
                == 1
            )
            assert tuple(baseline[tag] for tag in step) == (4, 1, 4, 4)
            # exp of the negative entropy times the size of the census.
            assert 3**6 * 2**2 * 5**5 < 4**12
        if step is SHIFT:
            assert not difference(step, lambda tag: tag[0])
            assert sum(abs(n) for n in delta.values()) == 8

            # Opposite shifts only permute the pooled cell counts.
            def counts(t):
                cells = Counter()
                for tag, n in baseline.items():
                    cells[label(tag)] += n + t * step.get(tag, 0)
                return sorted(cells.values())

            assert counts(-1) == counts(1)
            # The two cells that change the relative entropy at R.
            ratios = []
            for z, m in SIGNS:
                cell = (-1, -1, z, m)
                n = sum(
                    weight for tag, weight in baseline.items() if label(tag) == cell
                )
                k = sum(label(tag) == cell for tag in baseline)
                ratios.append(F(n, 3 * k))
            assert ratios == [F(2, 3), F(8, 9), F(4, 3), F(4, 3)]
            assert [delta.get((-1, -1, z, m), 0) for z, m in SIGNS] == [1, -1, 0, 0]

    # The same funded preparation can give opposite signs to two scores.
    combined = {
        tag: 4 * SHIFT.get(tag, 0) + EARLY.get(tag, 0)
        for tag in SHIFT.keys() | EARLY.keys()
    }
    assert all(abs(n) < 5 * baseline[tag] for tag, n in combined.items())
    for keys, goal in ((receiver.__getitem__, 4), (label, -4)):
        score = sum(
            n for (_, _, z, m), n in difference(combined, keys).items() if z == m
        )
        assert score == goal


def frames():
    # Reconstruct the null contraction from three directional contractions.
    g = F(5, 3)
    v = F(4, 5)
    coefs = [(g * g, 2 * g * g * d, g * g * d * d) for d in (v, -v)] + [(1, 0, 0)]
    weights = [F(k, 160) for k in (81, 9, -90)]
    assert sum(weights) == 0 and sum(map(abs, weights)) == F(9, 8)
    assert [
        sum(w * r[i] for w, r in zip(weights, coefs, strict=True)) for i in range(3)
    ] == [1, 2, 1]
    assert (g * g - 1) / (g * g + 1) == F(8, 17)


def phase(data, junction, home, books, private, receiver):
    pool = 2 * list(Q["enroll"](1)) + list(Q["enroll"](0))
    changes(data, pool, home, books, private, receiver)
    turned = [(Q["rotate"](v), x) for v, x in pool]
    assert [junction[k] for k in pool] == [junction[k] for k in turned]
    for tickets, counts, hits in [(pool, (4, 8, 8, 4), 8), (turned, (6, 6, 12, 0), 6)]:
        hist = Counter(data[k] for k in tickets)
        assert all(
            tuple(hist[a, b, z, m] for z, m in SIGNS) == counts for a, b in SIGNS
        )
        retained = [
            (*data[k][:2], data[k][2] if data[k][:2] == (-1, -1) else None, data[k][3])
            for k in tickets
        ]
        assert sum(z == m for _, _, z, m in retained) == hits
        assert sorted(Counter(retained).values()) == (
            [4, 4, 8, 8] + [12] * 6 if hits == 8 else [6, 6] + [6] * 3 + [12] + [18] * 3
        )


def audit(original):
    w = original["mount"][0]
    dose, late, date, author = (51, 3, 3, 1053) if w == 4 else (33, 6, 14, 32676983)
    lab = read(RELEASE / f"opening{w}.json.gz", OPEN["HASHES"][w])
    root, home, e = original["root"], lab["receiver"], lab["source"]
    assert lab["station"] == (1096 if w == 4 else 32674312)
    assert (root, home, e) == (
        (1028, 2051, 90) if w == 4 else (32674306, 32674329, 32677266)
    )
    chart = {int(u): v for u, v in lab["chart"].items()}
    start = {
        c[k]: m
        for c in original["cells"]
        for k, (_, m, _) in R["D"]["template"]().items()
    }
    for grant in (dose - 1, dose):
        stop = date - int(grant < dose)
        junction, data, directions = {}, {}, {}
        books, private, receiver, terminal = {}, {}, {}, {}
        groups = [{} for _ in range(stop)]
        rows = [{} for _ in range(stop)]
        for ticket in TICKETS:
            v, x = ticket
            tag = f"{v}{x}0"
            row = lab["rows"][tag][str(grant)]
            words = {int(u): bytes.fromhex(word) for u, word in row["words"].items()}
            src, pages = C["match"](words, chart, start)
            marks = C["marks"](words, e, home, src)
            assert (
                marks == row["front"]
                and len(marks) == stop
                and not any(marks[: date - 1])
            )
            ii, jj = C["indices"](words[home]), C["indices"](words[root])
            counts = {u: Counter(c % 8 for c in word) for u, word in words.items()}
            check_partition(directions, grant, counts)
            j = prefix(words, pages, root, jj, 3)
            a, b, u = tuple(C["sign"](words[root][i]) for i in jj[:3])
            if w == 4:
                a, b = b, a
            z = a * b * u
            assert z == R["observe"](j[0])
            junction[ticket] = j
            ref = original["records"][tag + "4"]
            m = R["observe"](bytes.fromhex(ref[str(root)])[:4])
            data[ticket] = (a, b, z, m)
            for t in range(1, stop + 1):
                view = prefix(words, pages, home, ii, t, marks)
                key = decode(view, late, date)
                answer = z if t >= late and a == b == -1 else None
                assert key == (
                    (a,) if t == 1 else (a, b, answer, m if t == date else None)
                )
                if answer == 1 and t == late:
                    assert dict(view[1][-1])[3] == (author, 1)
                check_partition(groups[t - 1], key, view)
                rows[t - 1][ticket] = key
            if grant == dose:

                def signs(h):
                    return tuple(
                        C["sign"](words[h][k]) for k in C["indices"](words[h])[:2]
                    )

                va, vb, vc = (cell["v"] for cell in original["cells"])
                assert vc == (77 if w == 4 else 32676905)
                assert signs(vc) == (a * b * m, u)
                end = tuple(
                    (
                        h,
                        reduce(or_, (op // 8 for op in word), start.get(h, 0)),
                        tuple(sorted(pages[h, len(word) - 1].items())),
                    )
                    for h, word in sorted(words.items())
                    if word
                )
                check_partition(terminal, x, end)
                private[tag] = (signs(va), signs(vb), signs(vc))
                fronts = {
                    home: tuple(marks),
                    e: tuple(C["marks"](words, home, e, src)),
                }
                receiver[tag] = rows[-1][ticket]
                books[tag] = {
                    h: (
                        word,
                        tuple(
                            tuple(sorted(pages[h, k].items())) for k in range(len(word))
                        ),
                        fronts.get(h, ()),
                    )
                    for h, word in words.items()
                    if word
                }
        assert len(set(junction.values())) == 8
        assert len(set(data.values())) == 16
        for t, (g, partition) in enumerate(zip(groups, rows, strict=True), 1):
            assert (
                len(g)
                == len(set(g.values()))
                == (2 if t == 1 else 4 if t < late else 5 if t < date else 10)
            )
            two_probes(partition, 32 if t < late else 28 if t < date else 14)
        if grant == dose:
            four_rows(data)
            phase(data, junction, home, books, private, receiver)
            print(w, "entropy classes", (8, 8, 16), "combined scores (+4,-4)/480")
            print(
                w,
                "R and V scores per 96 tickets",
                "shift (+1,0), early (0,-4), blind (0,0)",
            )
        print(w, grant, "R classes by credit", [len(g) for g in groups])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    frames()
    labs = read(C["QDIR"] / "books.json.gz", R["DIGEST"])
    assert [lab["mount"][0] for lab in labs] == [4, 5, 6]
    for original in labs:
        audit(original)
