"""Which timing comparisons survive changes in the set of readers?"""

from collections import Counter
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "within.py"))
D = W["D"]


class History:
    """Project the full order onto the named receipts and their dispatches."""

    def __init__(self, w, sink):
        def events(home, item):
            return [(home, i) for i, e in enumerate(w[home]) if e == item]

        self.a = events(131, (1, 170))
        self.b = events(170, (1, 135))
        self.s = events(170, (0, 131))
        self.stops = self.a + self.b + self.s
        self.stops += [
            (u, i)
            for u, v in ((131, 170), (170, 131))
            for i, (inc, peer) in enumerate(w[u])
            if peer == v and (u == 131 and not inc or u == 170 and inc)
        ]
        self.stops += [(135, i) for i in range(len(w[135]))]
        self.flags = {e: 1 << i for i, e in enumerate(self.stops)}
        graph = D["N"]["R"]["H"]["graph"](w, sink)
        # Each bit says that this signed record reaches that stop.
        reached = dict.fromkeys(graph, 0)
        reached.update(self.flags)
        for e in reversed(list(TopologicalSorter(graph).static_order())):
            for p in graph[e]:
                reached[p] |= reached[e]
        self.reached = reached
        self.others = Counter(
            (u, m) for (u, _), m in reached.items() if m and u not in (131, 170)
        )

    def before(self, x, y):
        return bool(self.reached[x] & self.flags[y])

    def extension(self, i, j):
        """Count additions on the other books from A_i to B_j."""
        a = self.flags[self.a[i - 1]]
        b = self.flags[self.b[j - 1]]
        extra = Counter()
        for (u, m), n in self.others.items():
            if m & a:
                assert m & b
            elif m & b:
                extra[u] += n
        return extra

    def features(self):
        """A common monotone function can price individual signed entries."""
        x = self.flags[self.a[9]], self.flags[self.b[12]]
        y = self.flags[self.a[27]], self.flags[self.b[32]]

        def vector(e):
            flag = self.flags[e]
            base = first = last = 0
            for (u, m), n in self.others.items():
                if not m & flag:
                    continue
                if (m & x[1]) and not m & x[0]:
                    first += n * (u == 135)
                elif (m & y[1]) and not m & y[0]:
                    last += n * (u == 135)
                else:
                    base += n
            return base, first, last

        return [vector(e) for e in self.a + self.b]

    def prefixes(self, u):
        entries = [(m, n) for (v, m), n in self.others.items() if v == u]
        return [
            sum(n for m, n in entries if m & self.flags[e]) for e in self.a + self.b
        ]

    def verify(self, dates, strict=True):
        # Every order relation, including paths via all undated entries.
        # A successor cannot be earlier, or equal when strict.
        by_date = {}
        for e, date in dates.items():
            by_date.setdefault(date, []).append(e)
        seen = 0
        for date, group in sorted(by_date.items()):
            same = sum(self.flags[e] for e in group)
            for e in group:
                blocked = seen | (same ^ self.flags[e]) if strict else seen
                assert not self.reached[e] & blocked, (e, date)
            seen |= same


def archived_orders():
    """Check both new prices on the previous pulse comparisons."""
    from gzip import decompress
    from hashlib import sha256
    import json

    path = HERE.parent / "returns/peer/drift/pulses"
    module = run_path(str(path / "payer.py"))
    raw = decompress((path / "payer.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == module["DIGEST"]
    rows = D["archive"]("compared", D["SUMMARY"])
    assert set(json.loads(raw)) == set(rows) | {"within"}
    for group, cases in json.loads(raw).items():
        if group == "within":
            continue
        assert cases.keys() == rows[group].keys()
        for k, prefix in cases.items():
            low, high = module["constraints"](rows[group][k], prefix)
            for i, j, n in low:
                assert 40 * j - 46 * i - 22 * n <= 122
                assert 40 * j - 46 * i - 23 * n < 123
                assert 40 * j - 46 * i - 26 * n < 129
            for i, j, n in high:
                assert n > 0
                assert 40 * j - 46 * i + 22 * n >= 122
                assert 40 * j - 46 * i + 23 * n > 123
                assert 40 * j - 46 * i + 26 * n > 129
                assert 40 * j - 46 * i + 25 * n >= 128
            if (group, k) == ("final", "A/long6-71"):
                assert (27, 33, 2) in high


def older():
    earlier = D["archive"]("compared", D["SUMMARY"])
    targets = set()
    distinct = set()
    for name in ("dispatch", "watches"):
        for k, w, r, _ in D["panels"](name):
            row = earlier[name][k]
            if not row[5]:
                continue
            key = D["setting"](name, k)
            if key in targets:
                continue
            targets.add(key)
            # Use the decoded directed partners, not just the slot numbers.
            book = tuple((u, tuple(word)) for u, word in sorted(w.items()))
            if book in distinct:
                continue
            distinct.add(book)
            h = History(w, r["sink"])
            av, bv = W["dates"](row, 30)
            n = h.prefixes(135)
            a, b = h.a, h.b
            assert n[11] == n[len(a) + 14]
            assert n[13] + 2 == n[len(a) + 16]
            t = {e: 2 * (v + 7 * y) for e, v, y in zip(a + b, av + bv, n, strict=True)}
            t[h.s[11]] = t[b[14]] + 1
            t[h.s[13]] = t[b[16]] - 1
            h.verify(t)
            assert (t[a[13]] - t[h.s[13]]) - (t[a[11]] - t[h.s[11]]) == -2
    assert len(targets) == 64 and len(distinct) == 48
    print(
        "Reversal on", len(targets), "settings,", len(distinct), "distinct signed books"
    )


def threshold(h, row, exceptional):
    a, b, s = h.a, h.b, h.s
    assert h.before(a[9], b[12]) and h.before(b[20], s[16])
    assert h.before(s[27], b[32])
    assert h.extension(10, 13) == {135: 5, 100: 3}
    assert not h.extension(17, 21)
    assert h.before(b[29], a[24]) == (not exceptional)
    assert len(h.extension(25, 30)) == (27 if exceptional else 0)
    extra = h.extension(28, 33)
    feature = h.features()

    def verify(p, q, o, x, y, f, strict, positive=False):
        dates = [p * i + o for i in range(len(a))] + [
            q * (i + 1) for i in range(len(b))
        ]
        t = {e: d + z for e, d, z in zip(a + b, dates, f, strict=True)}
        assert t[b[12]] - t[a[9]] == 13 * q - o - 9 * p + x
        assert t[a[16]] - t[b[20]] == o + 16 * p - 21 * q
        assert t[a[27]] - t[b[32]] == o + 27 * p - 33 * q - y
        t[s[16]] = t[b[20]] + int(strict)
        t[s[27]] = min(t[b[32]], t[a[27]]) - int(strict)
        h.verify(t, strict)
        diff = (t[a[27]] - t[s[27]]) - (t[a[16]] - t[s[16]])
        if positive:
            assert diff > 0
        else:
            assert diff < 0 if strict else diff == 0

    def corner(p, q, o, x, y, strict=False):
        # Clear denominators even when the 135 increment is split unevenly.
        p, q, o, x, y = [v * 420 for v in (p, q, o, x, y)]
        assert x % 5 == y % extra[135] == 0
        f = [1000 * q * k + x * i // 5 + y * j // extra[135] for k, i, j in feature]
        verify(p, q, o, x, y, f, strict)

    verify(92, 80, 210, 0, 0, [80000 * k for k, _, _ in feature], True, True)
    corner(8, 7, 19, 0, 4)
    if exceptional:
        corner(12, 11, 39, 4, 0)
    else:
        corner(9, 8, 24, 1, 3)
        corner(12, 11, 42, 7, 0)
    corner(46, 40, 105, 0, 40, True)
    corner(108, 100, 420, 100, 0, True)

    if row[0][27] != row[1][32]:
        return False
    assert extra[135] == 4 and not extra[100]
    left, right = h.prefixes(135), h.prefixes(100)

    def linear(p, q, o, c, d, strict=False):
        # Fixed prices c and d for every entry on 135 and 100.
        f = [
            1000 * sum(v) + c * i + d * j
            for v, i, j in zip(row[0] + row[1], left, right, strict=True)
        ]
        verify(p, q, o, 5 * c + 3 * d, 4 * c, f, strict)

    verify(92, 80, 210, 0, 0, [1000 * sum(v) for v in row[0] + row[1]], True, True)
    linear(128, 115, 378, 7, 0)
    linear(36, 33, 126, 0, 7)
    linear(111, 100, 340, 8, 0, True)
    linear(324, 300, 1260, 0, 100, True)
    return True


def direct(w, u, v, initial):
    n = initial
    result = []
    for i, (inc, p) in enumerate(w[u]):
        n += inc
        if p == v:
            result.append(((u, i), n, inc))
    return result


def last(h, w, r, m, late=False, middle=109, changed_first=False, flipped=False):
    a = direct(w, 131, 170, r["start"]["131"][0])
    b = direct(w, 170, 131, r["start"]["170"][0])
    assert len(a) == len(b) == 70
    links = []
    for (e, _, i), (f, _, j) in zip(a, b, strict=True):
        assert i + j == 1
        send, receive = (f, e) if i else (e, f)
        assert h.before(send, receive)
        links.append((send, receive))
    assert [p[1:] for p in a[-3:]] == [(132, 0), (133 + late, 1), (135, 0)]
    assert [p[1:] for p in b[-3:]] == [(110, 1), (112, 0), (113, 1)]
    # The three issue events follow the indicated local receipt immediately.
    for (u, i), _ in links[-3:]:
        assert w[u][i - 1][0] == 1

    def clean(e, f):
        # Each receipt has exactly two direct predecessors.
        u, i = f
        return h.before((u, i - 1), e)

    assert [clean(e, f) for e, f in links[-3:]] == [True, not late, True]
    assert [clean(h.s[j - 1], h.a[j - 1]) for j in (17, 28)] == [
        not changed_first,
        True,
    ]
    stamp = m["131"]
    assert stamp["131"][108:112] == [109, middle if late else 112, 112, 112]
    assert stamp["170"][93:97] == [132, 132, 132, 135]
    assert sum(e[0] for e in w[131][: h.a[16][1] + 1]) + 23 == 85 - (
        changed_first and flipped
    )
    t = sum(e[0] for e in w[170][: h.s[16][1]])
    assert stamp["170"][t - 1] == (81 if changed_first else 84)


def dispatch_intervals(w, b, t):
    """All neighbours of these issues have fixed dates, even if each delay varies."""
    issues = [(135, i) for i, e in enumerate(w[135]) if e == (0, 170)]
    for e, f in zip(issues, b, strict=True):
        _, i = e
        assert i > 0 and w[135][i - 1] != (0, 170)
        assert t[f] - t[135, i - 1] == 16
        assert t[f] - t[e] == 1
        if i + 1 < len(w[135]):
            assert w[135][i + 1] != (0, 170)
            assert t[135, i + 1] - t[f] == 76


def payer(h, w, key, original=True):
    a, b = h.a, h.b
    counts = h.prefixes(135)
    outgoing = [i for i, item in enumerate(w[135], 1) if item == (0, 170)]
    assert counts[len(a) :] == outgoing

    def dates(o, c, k, d):
        t = {
            e: o + 46 * i + c * n
            for i, (e, n) in enumerate(zip(a, counts[: len(a)], strict=True))
        }
        t.update(
            {
                e: 40 * j + c * n
                for j, (e, n) in enumerate(zip(b, outgoing, strict=True), 1)
            }
        )
        j = 0
        for i, item in enumerate(w[135], 1):
            issue = item == (0, 170)
            j += issue
            t[135, i - 1] = c * i + 40 * j + (-d if issue else k)
        return t

    # The extended menu changes the feasible offset and the price at 135.
    h.verify(dates(128, 25, 50, 1), False)
    for k in (49, 51):
        h.verify(dates(129, 26, k, 1), False)
    chosen = dates(129, 26, 50, 1)
    h.verify(chosen)
    dispatch_intervals(w, b, chosen)
    if key == "B/twice7-71":
        assert h.before(a[31], (135, 220))
        assert chosen[135, 220] - chosen[a[31]] == 1
    if key == "B/further7-31":
        assert h.before((135, 195), a[27])
        assert chosen[a[27]] - chosen[135, 195] == 1
    if key.startswith("B/further7-"):
        if key in ("B/further7-50", "B/further7-71"):
            assert h.before(b[16], a[12])
            assert counts[12] == outgoing[16]
        return outgoing

    # Limiting prices for the two pulse trains.
    t = {
        e: 122 + 46 * i + 22 * n
        for i, (e, n) in enumerate(zip(a, counts[: len(a)], strict=True))
    }
    t.update(
        {
            e: 40 * j + 22 * n
            for j, (e, n) in enumerate(zip(b, outgoing, strict=True), 1)
        }
    )
    h.verify(t, False)
    for i, e in enumerate(a):
        for f, n in zip(b, outgoing, strict=True):
            if h.before(e, f):
                assert n > counts[i]
    for d in (1, 2):
        h.verify(dates(123, 22, 50, d))
        h.verify(dates(123, 23, 50, d))
        h.verify(dates(129, 26, 56, d))
    if original:
        h.verify(dates(117, 20, 45, 1))
        for x, y in ((43, 0), (47, 0), (43, 17), (47, 13)):
            h.verify(dates(117, 20, x, y), False)
        if key == "B/fresh7-0-14":
            assert h.before(a[31], (135, 220))
            t = dates(117, 20, 43, 1)
            assert t[a[31]] == t[135, 220] == 5943
            assert w[135][218:221] == ((1, 100), (0, 170), (1, 174))
        if key == "B/twice7-50":
            assert h.before((135, 115), a[15])
            t = dates(117, 20, 47, 1)
            assert t[a[15]] == t[135, 115] == 3127
    return outgoing


def local(w, r, m):
    peers = (170, 100, 174)
    mask = {}
    for v in peers:
        paid = [i for i, p in enumerate(w[135], 1) if p == (0, v)]
        book = [u for inc, u in w[v] if inc]
        used = [0]
        n = 0
        for u in book:
            n += int(u == 135)
            used.append(paid[n - 1] if n else 0)
        assert n == len(paid)
        base = r["start"][str(v)][0]
        marks = m[str(v if v != 170 else 131)]["131"]
        mask[v] = [used[max(0, mark - base)] for mark in marks]
    payers = [u for inc, u in w[131] if inc]
    return [[mask[v][i] for v in peers] for i, u in enumerate(payers) if u == 170]


def transfer():
    for name in ("funded", "peers", "four_reports"):
        misses = Counter()
        n = 0
        tested = set()
        total = 0
        for k, w, r, m in D["panels"](name):
            buyer = int(k.split("-")[-1])
            tested.add(buyer)
            h = History(w, r["sink"])
            nums = payer(h, w, k, False)
            marks = [
                x - r["start"]["135"][0]
                for x, v in zip(
                    m["135"]["170"], [p for inc, p in w[170] if inc], strict=True
                )
                if v == 135
            ]
            assert nums == [3 * j - 1 + x for j, x in enumerate(marks, 1)]
            total += len(nums)
            if name == "funded":
                assert [nums[j - 1] for j in (13, 21, 33)] == [
                    75,
                    123,
                    195 if buyer in (14, 29, 31, 50, 71) else 196,
                ]
                if buyer not in (44, 71):
                    assert h.before(h.b[17], h.a[13])
                    assert h.prefixes(135)[13] == nums[17]
                else:
                    payer(h, w, k)
            else:
                x = local(w, r, m)
                assert len(x) == len(h.a)
                assert h.prefixes(135)[: len(h.a)] == list(map(max, x))
                n += len(x)
                for i, v in enumerate((170, 100, 174)):
                    misses[v] += sum(t[i] > max(t[:i] + t[i + 1 :]) for t in x)
        assert tested == set(D["BUYERS"])
        print(name, total, "payments", flush=True)
        assert total == {"funded": 456, "peers": 445, "four_reports": 457}[name]
        if name == "peers":
            assert n == 384 and misses == {170: 372, 100: 0, 174: 12}
        if name == "four_reports":
            assert n == 385 and misses == {170: 381, 100: 0, 174: 4}
        if n:
            print(n, "receipts recovered at 131. Misses omitting a peer", dict(misses))


def control():
    originals = {}
    buyers = set()
    for k, w, r, m in D["panels"]("concentrated"):
        buyer = int(k.split("-")[-1])
        flipped = "reverse" in k
        late = buyer in (46, 71) or (buyer == 44 and not flipped)
        h = History(w, r["sink"])
        payer(h, w, k)
        last(h, w, r, m, late, 111 if buyer == 46 else 109, buyer in (29, 50), flipped)
        other = {u: word for u, word in w.items() if u != 131}
        assert originals.setdefault(buyer, other) == other
        assert (buyer, flipped) not in buyers
        buyers.add((buyer, flipped))
        if late:
            assert w[131][218] == (1, 96)
            assert w[131][219] == ((1, 170) if buyer == 44 else (0, 96))
        elif flipped and buyer == 44:
            assert w[131][218:220] == ((1, 170), (1, 96))
    assert buyers == {(i, flip) for i in D["BUYERS"] for flip in (False, True)}
    print("Priority control on", len(buyers), "releases")


D["DIGESTS"]["concentrated"] = (
    "b18bdd73e7bbae68076c96b7c186d9f2a2b85ba69e2943d721b39ddaa37afce4",
    24,
)


D["DIGESTS"]["funded"] = (
    "057f7fd5b63e0a85895ae170aaf14dcd04731f5adec46dff226e023b93932b64",
    12,
)
D["DIGESTS"]["peers"] = (
    "1b8ee8596e6a74a8909a2d8e53fac4baa8633c881c5c772efb32f5a15c150407",
    12,
)


D["DIGESTS"]["four_reports"] = (
    "77980890576cd6c277b4d1a74de90bcaa02f25a2b13cbcb78768b2b4e87b97d4",
    12,
)


def acquire():
    from gzip import compress, decompress
    from hashlib import sha256
    import json

    lab = run_path(str(HERE / "dispatch_acquire.py"))
    grants = {
        f"twice7-{u}": (
            (46, 14, 1),
            *((None, t, 7) for t in lab["BUYERS"]),
            (None, u, 2),
        )
        for u in lab["BUYERS"]
    }
    rows = {}
    lab["take"](rows, "B", lab["SET"]["SOURCE"]["B"], grants, None, ((170, 131),))
    flipped = {"reverse-131-" + k: v for k, v in grants.items()}
    lab["take"](rows, "B", lab["SET"]["SOURCE"]["B"], flipped, 131, ((170, 131),))

    def save(name, rows):
        raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / (name + ".json.gz")
        if not path.exists():
            with path.open("xb") as stream:
                stream.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        assert (sha256(raw).hexdigest(), len(rows)) == D["DIGESTS"][name]
        print(name, len(rows), sha256(raw).hexdigest(), flush=True)

    save("concentrated", rows)
    for extra, prefix, name, pairs in (
        (135, "fund7", "funded", ((170, 131), (170, 135))),
        (
            135,
            "further7",
            "four_reports",
            ((170, 131), (170, 135), (100, 131), (174, 131)),
        ),
        (100, "peer7", "peers", ((170, 131), (170, 135), (100, 131), (174, 131))),
    ):
        for row in lab["SET"]["NATIVE"]["SOURCE"].values():
            row["collar"]["grants"].setdefault(str(extra), 0)
        grants = {
            f"{prefix}-{u}": (
                (46, 14, 1),
                *((None, t, 7) for t in lab["BUYERS"]),
                (None, extra, 2 if name == "four_reports" else 1),
                (None, u, 1),
            )
            for u in lab["BUYERS"]
        }
        rows = {}
        lab["take"](rows, "B", lab["SET"]["SOURCE"]["B"], grants, None, pairs)
        save(name, rows)


def ratios():
    """A transfer test with no stop at a dispatch and no common time origin."""
    from fractions import Fraction

    def pulse(word, sender, stops):
        indices = [i for i, op in enumerate(word, 1) if op == (1, sender)]
        return [indices[j - 1] for j in stops]

    def credits(u, indices):
        return [
            r["start"][str(u)][0] + sum(inc for inc, _ in w[u][:i]) for i in indices
        ]

    seen = set()
    for key, w, r, m in D["panels"]("four_reports"):
        buyer = int(key.split("-")[-1])
        if buyer not in (0, 31):
            continue
        seen.add(buyer)
        delta = int(buyer == 31)
        aa, bb, _ = D["trace"](w, r["sink"], (135,))
        a, b = (10, 17, 28), (13, 21, 33)
        assert [aa[i - 1][0] for i in a] == [74, 123, 194 + 2 * delta]
        assert [bb[j - 1][0] for j in b] == [74, 123, 194]
        x = pulse(w[131], 170, a)
        y = pulse(w[170], 135, b)
        z = [73, 122, 193]
        assert x == [70, 119, 194 + delta] and credits(131, x) == [59, 84, 121]
        assert y == [58, 101, 165] and credits(170, y) == [46, 67, 99]
        assert credits(135, z) == [57, 82, 117]
        for i, j in zip(z, b, strict=True):
            assert w[135][i - 1][0] and w[135][i] == (0, 170)
            assert w[135][:i].count((0, 170)) == j - 1
        reports = local(w, r, m)
        assert [max(reports[i - 1]) for i in a] == [74, 123, 194 + 2 * delta]
    assert seen == {0, 31}
    # Affine numerator identity, checked coefficient by coefficient in P and C.
    assert 7 * (3 * 11 - 2 * 11) == 11 * 7 and 7 * (3 * 73 - 2 * 71) == 11 * 49
    assert Fraction(37, 25) != Fraction(11, 7)
    assert Fraction(32, 21) != Fraction(35, 25)
    assert 7 * 37 - 11 * 25 == -16 and 7 * 41 - 11 * 24 == 23
    assert Fraction(16, 25 * 23 + 24 * 16) < Fraction(50, 1547)
    print(
        "Three local receipt triples, both grants. Receipt counts fail the ratio tests."
    )


def same_view():
    """Identical local histories at 131 versus transferable prices of 135's entries."""
    from gzip import decompress
    from hashlib import sha256
    import json

    path = HERE.parent / "returns/peer/drift/pulses"
    module = run_path(str(path / "payer.py"))
    raw = decompress((path / "payer.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == module["DIGEST"]
    data = json.loads(raw)
    rows = D["archive"]("compared", D["SUMMARY"])
    for group, key, i, j, n, end, earlier in (
        ("final", "A/long6-71", 28, 33, 194, 196, True),
        ("final", "B/long6-71", 28, 33, 194, 196, True),
        ("0", "A/14", 30, 36, 214, 214, False),
        ("0", "B/14", 31, 37, 220, 220, False),
    ):
        a, b = data[group][key]
        assert (a[i - 1], b[j - 1]) == (n, end)
        low, high = module["constraints"](rows[group][key], (a, b))
        assert (i - 1, j, end - n) in (high if earlier else low)
    views = {}
    controls = {}
    for key, w, r, m in D["panels"]("four_reports"):
        u = int(key.split("-")[-1])
        if u not in (27, 31, 50):
            continue
        a, b, s = D["trace"](w, r["sink"], (135,))
        if u == 50:
            assert s[12] == 17 and a[12] == b[16] == (98,)
            controls[50] = True
            continue
        assert [a[i - 1][0] for i in (10, 17, 28)] == [74, 123, 194 if u == 27 else 196]
        assert [i for i, v in enumerate(w[131], 1) if v == (1, 170)][27] == 195
        prefix = w[131][:195]
        assert r["start"]["131"][0] == 23 and sum(x for x, _ in prefix) == 98
        views[u] = (r["start"]["131"], r["roster"]["131"], prefix, m["131"]["131"][:98])
        controls[u] = [m[str(v)]["131"][:98] for v in (100, 174)]
    assert controls[50] and views[27] == views[31]
    for left, right, at, x, y in zip(
        controls[27], controls[31], (107, 121), (160, 81), (161, 84), strict=True
    ):
        i = at - 24
        assert left[:i] == right[:i] and (left[i], right[i]) == (x, y)
    print(
        "Same 195 signed entries and 98 marks from 170. Reports from 100 and 174 separate the trials."
    )


def check():
    same_view()
    ratios()
    archived_orders()
    count = Counter()
    for k, w, r, marks in D["panels"]("within"):
        row = D["projection"](w, r, marks)
        h = History(w, r["sink"])
        payer(h, w, k)
        last(h, w, r, marks)
        special = k == "B/fresh7-27-46"
        count[special, threshold(h, row, special)] += 1
    assert count == {(False, True): 12, (False, False): 5, (True, False): 1}
    print("Exact bounds on", sum(count.values()), "purchases")
    control()
    transfer()
    older()


if __name__ == "__main__":
    import sys

    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire to repeat the releases.")
    if sys.argv[1:]:
        acquire()
    check()
