"""Transfer the two readings at 23 by an exact service recurrence."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fronts.py"))
R = F["R"]
D, SLOTS = R["D"], R["S"]["SLOTS"]
DIGEST = "f9ec16ad087fcbbcc734d6476f546d768dc9e3c5b1e0de1698205129bbdc50a6"
# Head, extra block, peak commitments through that block, delay pattern.
CASES = {
    (3, 10): (16, 52, (53, 54), "0101"),
    (3, 38): (14, 42, (55, 55), "1010"),
    (21, 10): (14, 42, (55, 55), "1100"),
    (21, 38): (18, 52, (54, 56), "0000"),
}
FORECAST = {
    (10, False): "0101",
    (38, True): "1010",
    (10, True): "1100",
    (38, False): "0000",
}


class Replay:
    """Use only transfers, local priority, next doors and carried marks."""

    def __init__(self, opening, rev, a, x, b, y):
        self.start, known, hand, lane, sides = opening
        self.rev = rev
        self.known = {u: list(pair) for u, pair in zip(D, known, strict=True)}
        self.hand = dict(zip(D, hand, strict=True))
        self.lane = lane
        self.sides = dict(zip(D, sides, strict=True))
        self.funds = {a: x, b: y}
        self.stock = {u: self.funds.get(u, 0) for u in D}
        self.peak = dict.fromkeys(self.funds, 0)
        self.full = dict.fromkeys(self.funds, True)
        self.words = {u: bytearray() for u in D}
        self.raw = [[], []]

    def step(self):
        pending = []
        for u in D:
            if self.sides[u] != self.lane:
                continue
            number = min(3, self.stock[u])
            if u in self.full:
                self.full[u] &= number == 3
            for _ in range(number):
                code = self.hand[u]
                self.hand[u] = (code + 1) % 3
                self.words[u].append(code)
                self.stock[u] -= 1
                v = D[u][code]
                if v:
                    assert self.sides[v] != self.lane
                    pending.append((u, v))
            if u in self.peak:
                self.peak[u] = max(self.peak[u], self.funds[u] - self.stock[u])
        for u, v in sorted(pending, reverse=self.rev):
            self.words[v].append(3 + SLOTS[self.rev, v].index(u))
            self.stock[v] += 1
            for i in (0, 1):
                self.known[v][i] = max(self.known[u][i], self.known[v][i])
            if v in (19, 40):
                i = int(v == 40)
                self.raw[i].append(self.known[v][1 - i])
                self.known[v][i] = self.start[i] + len(self.raw[i])
        self.lane ^= 1

    def run(self, count):
        for _ in range(count):
            self.step()
        return self

    def finish(self):
        for _ in range(2000):
            if not any(self.stock.values()):
                return self
            self.step()
        raise AssertionError("No clearance")

    def report(self):
        return [w.hex() for w in self.words.values()], self.raw

    def local(self):
        return F["clip"](self.raw, self.start)

    def code(self):
        w = self.words[23]
        assert (
            w[0] >= 3 and w.index(0) == 1 and w.index(0, 2) == (8 if w[7] >= 3 else 7)
        )
        first = SLOTS[self.rev, 23][w[0] - 3]
        return FORECAST[first, w[7] >= 3]

    def warning(self, launch):
        w = self.words[23]
        i = [i for i, a in enumerate(w) if a == 0][launch - 1]
        flag = (3 + SLOTS[self.rev, 23].index(38)) in w[i + 1 : w.index(1, i + 1)]
        # Only signed entries are needed. Starting at 23's first door,
        # every third issue is again to 40.
        assert i + 1 == 6 * launch - 4
        assert (w[i + 2] >= 3) == flag
        assert w.index(0, i + 1) - i == 7 - int(flag)
        return flag


def signs(replay):
    return tuple(v >= 3 for v in replay.words[23][:32])


def classify(r, word):
    bits = signs(r)
    if bits[7]:
        assert word == ("1100" if bits[31] else "1010")
    else:
        assert word == ("0101" if bits[25] else "0000")
    # The second sign is known before issue seven to 40.
    assert list(r.words[23][:32]).count(0) <= 6


def forecast(replay, word, n):
    assert replay.code() == word
    u, v = replay.local()
    for t in range(n):
        j = 4 + 3 * t
        i = j + 1 + int(word[t % 4])
        assert u[i - 2] < j == u[i - 1]
        assert v[j - 2] < j - 2 == v[j - 1]


def exact_prefix(r, word):
    # Check every entry, including the parts between advances and old marks.
    n, m = map(len, r.raw)
    first = {2: 123}
    for t, j in enumerate(range(4, m + 1, 3)):
        first[j + 1 + int(word[t % 4])] = j + 122
    k = 121
    for i, v in enumerate(r.raw[0], 1):
        k = first.get(i, k)
        assert v == k
    assert r.raw[1] == [120 + 3 * (j // 3) for j in range(m)]
    for i, w, count in [
        (19, bytes((3, 1, 3, 2, 3, 0)), n),
        (40, bytes((3, 2, 3, 0, 3, 1)), m),
    ]:
        assert r.words[i] == (w * (count // 3 + 1))[: len(r.words[i])]


def cycle(opening, rev, a, b):
    head, period, peak, word = CASES[a, b]
    low = Replay(opening, rev, a, 16, b, 16).run(head)
    high = Replay(opening, rev, a, 56, b, 56).run(head + period)
    assert all(low.full.values()) and all(high.full.values())
    assert tuple(high.peak.values()) == peak
    assert tuple(low.peak.values()) == tuple(v - 40 for v in peak)
    assert (low.lane, low.hand, low.stock) == (high.lane, high.hand, high.stock)
    assert all([v + 12 for v in low.known[u]] == high.known[u] for u in D)
    assert tuple(map(len, low.raw)) == ((3, 4) if (a, b) == (3, 10) else (4, 4))
    assert all(len(y) == len(x) + 12 for x, y in zip(low.raw, high.raw))
    assert len(high.words[23]) - len(low.words[23]) == 72
    assert low.words[23].count(0) == 4 and high.words[23].count(0) == 16
    assert low.code() == high.code() == word
    forecast(high, word, 4)
    classify(high, word)
    # Check both complete signed prefixes and every raw mark.
    exact_prefix(low, word)
    exact_prefix(high, word)
    assert len(high.words[19]) == len(low.words[19]) + 24
    assert high.words[40] == (bytes((3, 2, 3, 0, 3, 1)) * 6)[: len(high.words[40])]
    assert len(high.words[40]) == len(low.words[40]) + 24
    # Through this cut, a larger grant at either source cannot change the prefix.
    for x, y in product(range(47, 61), repeat=2):
        r = Replay(opening, rev, a, x, b, y).run(head + period)
        for i in (a, b):
            if r.funds[i] == 60:
                assert r.full[i]
        # At the lower edge some small pairs need the tail of clearance.
        # With a capped donor, check everything by the original cut.
        if min(x, y) == 47 and max(x, y) < 60:
            r.finish()
        if (a, b, y) == (21, 38, 47):
            forecast(r, word, 3)
            assert r.local()[0][13] == 10
        else:
            forecast(r, word, 4)
    if (a, b) == (3, 10):
        assert not high.warning(6) and high.local()[0][10] == 10


def balanced(r, n, word):
    count = 3 * n // 10
    assert len(r.raw[0]) == len(r.raw[1]) == count
    exact_prefix(r, word)
    assert len(r.words[19]) == len(r.words[40]) == 2 * count
    assert r.raw[1] == [120 + 3 * (j // 3) for j in range(count)]
    forecast(r, word, count // 3 - 1)
    if n >= 40:
        classify(r, word)


def upset(r, offset):
    u, v = r.local()
    j = offset + 10
    forecast(r, "0101", offset // 3 + 2)
    # Normal marks at 40 through receipt j-3. The next one changes.
    assert v[: j - 3] == [max(0, 3 * (i // 3) - 1) for i in range(j - 3)]
    assert (v[j - 3], v[j - 1]) == (j - 2, j + 1)
    assert u[j + 4] < j == u[j + 5]
    assert r.raw[1][: j - 3] == [120 + 3 * (i // 3) for i in range(j - 3)]
    assert r.words[40][: 2 * (j - 3)] == (bytes((3, 2, 3, 0, 3, 1)) * j)[: 2 * (j - 3)]
    assert r.warning(j - 4)
    assert all(not r.warning(i) for i in range(6, j - 4, 12))


def unequal(opening, rev):
    # Exact failing lower edge of the threshold for four launches.
    r = Replay(opening, rev, 21, 56, 38, 47).finish()
    forecast(r, "0000", 3)
    assert r.local()[0][13:15] == [10, 13]
    # At and above 69, the left donor is still saturated at the target.
    for x in (67, 68, 69):
        r = Replay(opening, rev, 3, x, 10, 20)
        for _ in range(100):
            if len(r.raw[0]) >= 16:
                break
            r.step()
        upset(r, 0)
        if x == 69:
            assert r.full[3] and r.peak[3] == 69
    assert len(Replay(opening, rev, 3, 66, 10, 20).finish().raw[0]) == 15


def check():
    data = R["read"](HERE / "warning.json.gz", DIGEST)
    assert [row[0] for row in data] == [
        [rev, 0, 0, 1, 113, 118] for rev in (False, True)
    ]
    for key, opening, *cases in data:
        rev = key[0]
        assert opening[0] == [121, 122] and opening[2] == list(R["S"]["START"][1])
        assert opening[3:] == [0, [1, 0] * 4]
        runs = {}
        for menu, words, raw in cases:
            r = Replay(opening, rev, *menu).finish()
            assert r.report() == (words, raw)
            F["audit"](words, rev, r.local())
            runs[tuple(menu)] = r
        assert len(runs) == len(cases) == 20
        for a, b in CASES:
            cycle(opening, rev, a, b)
            for n in (20, 40, 60, 80):
                balanced(runs[a, n, b, n], n, CASES[a, b][-1])
        for n in (40, 60, 80):
            left, right = signs(runs[3, n, 38, n]), signs(runs[21, n, 10, n])
            assert left[:31] == right[:31] and left[31] != right[31]
        unequal(opening, rev)
        edge = runs[21, 216, 38, 207]
        forecast(edge, "0000", 19)
        assert edge.local()[0][61:63] == [58, 61]
        poor = runs[3, 347, 10, 300]
        rich = runs[3, 347, 10, 340]
        upset(poor, 84)
        assert len(poor.raw[0]) == 100 and len(runs[3, 346, 10, 300].raw[0]) == 99
        forecast(rich, "0101", 32)
        assert not rich.warning(90)
        assert poor.words[40][:182] == rich.words[40][:182]
        assert poor.raw[1][:91] == rich.raw[1][:91]
        assert poor.local()[1][91] == 92 and rich.local()[1][91] == 89
        assert rich.local()[1][93] == 92
        assert poor.local()[0][99] == 94 and rich.local()[0][94] == 94
    print(
        "40 native trials and both priorities verified. A 40-unit increment adds 12 receipts. Warning on 91, change on 92."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
