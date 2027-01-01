"""Local clocks and matched marks. Keep the buyer bills blind to both arm series."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "f9e2f99c56551fe117744ebf8a60c8326e8474ee79156c7ddf73e5b089b29773"
WINDOW = slice(24, 88)
EXPECT = {
    (662994, "free"): [62, 63, 64, 65, 66, 66, 67, 69],
    (662994, "F"): [61, 62, 64, 64, 65, 65, 67, 68],
    (662994, "Y"): [62, 63, 64, 64, 66, 66, 67, 68],
    (1728332, "free"): [63, 63, 64, 65, 66, 67, 67, 68],
    (1728332, "F"): [62, 62, 63, 65, 65, 66, 66, 68],
    (1728332, "Y"): [62, 63, 64, 65, 65, 67, 67, 68],
}


def groups(word):
    """Use the three consecutive issues at a saturated sender as delimiters."""
    g = word.split(bytes(range(3)))
    assert not g[0] and len(g) >= 90
    assert all(all(3 <= c <= 5 for c in w) for w in g[1:89])
    return g[1:89]


def prices(bills, stop, extra, remainder=0):
    """Only requests, an external count and the uncompleted turn correction."""
    base, later = [bills[k]["requests"] for k in ("24", str(stop))]
    bp, bd = [a.count("1") - b.count("1") for a, b in zip(later, base, strict=True)]
    received = 2 * (stop - 24) - bp
    fast = 3 * (stop - 24) - bd - extra + remainder
    return bp, bd, extra, received - fast, fast


def forecast(chart, sites, arm, tag):
    """Two local door counters plus their last reports. No use of measured series."""
    p, h, d, s, x, f, y = sites
    middle, far, inputs = (s, x, 1) if tag == "X" else (f, y, 2)
    ha = hb = owed = ready = latest = learned = 0

    def phase():
        a = sum(1 - 3 * int(v == far) for v in chart[middle][0][:ha])
        b = sum(3 - int(v == middle) for v in chart[far][0][:hb])
        return (owed + 3 * ready + a + b) % 8

    direct, outbound, back = [], [], []
    next_doors = []
    for j in range(1, 89):
        back.append(learned)
        if j == 17 and arm == "Y" and far == y:
            ready += 2
        # The leaf spends what the previous contact left.
        returned = False
        for _ in range(min(ready, 3)):
            if chart[far][0][hb] == middle:
                latest = len(outbound)
                returned = True
            hb = (hb + 1) % 3
        # At most one of the leaf's issues can pay the middle register.
        issued = min(ready, 3)
        ready -= issued
        owed += inputs + int(returned)
        if j == 17 and arm == "F" and middle == f:
            owed += 2
        issues = min(owed, 3)
        destinations = [chart[middle][0][(ha + i) % 3] for i in range(issues)]
        ha = (ha + issues) % 3
        next_doors.append(ha)
        owed -= issues
        if far in destinations:
            ready += 1
            outbound.append(j - 1)
        if p in destinations:
            learned = latest
        direct.append(int(p in destinations))
        shift = {"free": 0, "F": 2, "Y": 6}[arm] if tag == "Y" and j >= 17 else 0
        assert phase() == (j * inputs + shift) % 8
    return direct, outbound, back, next_doors


def timed(tag, raw, chart, sites, books, outbound, back):
    """Match actual credits across the two registered books via the passive marks."""
    p, h, d, s, x, f, y = sites
    out, home = raw
    leaf = x if tag == "X" else y
    assert len(out) == sum(v >= 3 for v in books[leaf])
    ordinal = [0]
    reading = []
    seen = []
    costs = []
    last = 0
    for k in books[h]:
        if k < 3:
            continue
        n = len(ordinal)
        peer = home[n - 1]
        from_p = chart[h][1][k - 3] == p
        ordinal.append(ordinal[-1] + int(from_p))
        if from_p:
            reading.append(peer)
        if 24 < ordinal[-1] <= 88 and peer > last:
            assert from_p and 0 < peer <= len(out)
            seen.append(ordinal[-1])
            costs.append((ordinal[-1] - ordinal[out[peer - 1]], n - out[peer - 1]))
        last = peer
    assert len(home) + 1 == len(ordinal)
    assert [ordinal[i] for i in out[: len(outbound)]] == outbound
    assert reading[:88] == back
    period = 8 if tag == "X" else 4
    assert len(seen) * period == 64 and all(
        j - i == period for i, j in zip(seen, seen[1:])
    )
    assert all(k == 3 for k, _ in costs)
    return seen[0], Counter(r for _, r in costs)


def extend(word, reference):
    """Predict 64 presences from an unlabelled prefix against a cyclic template."""
    n = len(reference)
    cycle = list(map(int, reference)) * 2
    rotations = [cycle[k : k + n] for k in range(n)]
    assert len({tuple(w[: n - 2]) for w in rotations}) < n
    assert len({tuple(w[: n - 1]) for w in rotations}) == n
    (matched,) = [w for w in rotations if w[: n - 1] == word]
    return matched * (64 // n)


def observe(chart, sites, lab, arm, books):
    p, h, d, s, x, f, y = sites
    outside = {3 + i for i, u in enumerate(chart[d][1]) if u != f}
    ext = [sum(k in outside for k in group) for group in groups(books[d])]
    bills = lab["runs"][arm]["bills"]
    bp, bd, e, slow, fast = prices(bills, 88, sum(ext[WINDOW]))
    g = groups(books[p])

    def contact(u):
        return [int(3 + chart[p][1].index(u) in t) for t in g]

    assert contact(h) == [1] * 88
    predictions = (
        extend(contact(s)[24:31], "10010100"),
        extend(contact(f)[24:27], "1110"),
    )
    assert predictions == (contact(s)[WINDOW], contact(f)[WINDOW])
    initial = bills["24"]["requests"][0].count("1")
    for k, (a0, b0) in enumerate(zip(*predictions, strict=True), start=25):
        initial += 2 - a0 - b0
        if str(k) in bills:
            assert bills[str(k)]["requests"][0].count("1") == initial
    delays = []
    turns = {}
    for tag, u, paid, period in [("X", s, slow, 8), ("Y", f, fast, 4)]:
        direct, forward, back, doors = forecast(chart, sites, arm, tag)
        assert doors[23] == doors[87]
        turns[tag] = doors
        assert contact(u) == direct
        train = direct[WINDOW]
        assert sum(train) == paid == 3 * 64 // period
        assert (
            next(k for k in range(1, len(train) + 1) if train == train[k:] + train[:k])
            == period
        )
        delays.append(
            timed(tag, lab["marks"][tag + arm], chart, sites, books, forward, back)
        )
    a, b = contact(s)[WINDOW], contact(f)[WINDOW]
    doors = turns["Y"]
    assert (
        sum(
            int(3 + chart[d][1].index(f) in v) != k
            for v, k in zip(groups(books[d])[WINDOW], b, strict=True)
        )
        == 32
    )
    for stop in (*range(25, 33), 87, 88):
        # Accounting for a partial revolution needs only F's two door positions.
        pending = [
            chart[f][0][i % 3]
            for i in range(doors[23], doors[23] + (doors[stop - 1] - doors[23]) % 3)
        ]
        diff = pending.count(p) - pending.count(d)
        _, _, _, ns, nf = prices(bills, stop, sum(ext[24:stop]), diff)
        assert (ns, nf) == (sum(a[: stop - 24]), sum(b[: stop - 24]))
        if stop == 87 and arm == "free" and p == 662994:
            assert (nf, nf - diff) == (48, 47)
    assert [bills[str(j)]["requests"][0].count("1") for j in range(25, 33)] == EXPECT[
        p, arm
    ]
    crosses = [
        sum(i * j for i, j in zip(a, b[t:] + b[:t], strict=True)) for t in range(4)
    ]
    assert (
        crosses
        == {"F": [24, 16, 16, 16], "free": [16, 24, 16, 16], "Y": [16, 16, 24, 16]}[arm]
    )
    return (a, b), (bp, bd, e), crosses, delays


def purchase(chart, bank, hand, payers, bill):
    stock = bank.copy()
    posts = defaultdict(bytearray)
    for u, bits in zip(payers, bill["requests"], strict=True):
        assert len(bits) == 360 and stock[u] >= 1
        for i, bit in enumerate(bits):
            assert bit == str(int(stock[u] == 1))
            stock[u] += int(bit) - 1
            k = (hand[u] + i) % 3
            v = chart[u][0][k]
            assert v != -1 and v not in payers
            posts[u].append(k)
            posts[v].append(3 + chart[v][1].index(u))
            stock[v] += 1
        assert stock[u] == 1
    assert {str(k): v.hex() for k, v in posts.items()} == bill["jobs"]


def replay(sites, chart, arm, run, marks):
    """Independent lane replay of complete books including both passive registrations."""
    p, h, d, s, x, f, y = sites
    stock = Counter({v: 321 if v in (p, h, d) else 1 for v in sites})
    hand = Counter()
    logs = defaultdict(bytearray)
    registered = (h, x, y)
    known = {u: Counter() for u in registered}
    counts = Counter()
    front = defaultdict(list)
    idle = lane = t = 0
    while idle < 2:
        pending = defaultdict(list)
        paid = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                paid = True
                k = hand[u]
                logs[u].append(k)
                hand[u] = (k + 1) % 3
                stock[u] -= 1
                v = chart[u][0][k]
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for i in sorted(slots):
                u = chart[v][1][i]
                counts[v] += 1
                stock[v] += 1
                logs[v].append(3 + i)
                for source in registered:
                    kv = known[source]
                    kv[v] = counts[v] if v == source else max(kv[v], kv[u])
                    if v in registered and v != source:
                        front[v, source].append(kv[v])
                if v == p and u == h:
                    t += 1
        if lane == 1 and t <= 88:
            if t == 16 and arm != "free":
                stock[f if arm == "F" else y] += 2
            if str(t) in run["bills"]:
                purchase(chart, stock, hand, (p, d), run["bills"][str(t)])
        idle = 0 if paid else idle + 1
        lane = 1 - lane
    assert {str(u): w.hex() for u, w in logs.items()} == run["words"]
    assert stock[-1] == run["loss"] and max(v for k, v in stock.items() if k >= 0) == 1
    for tag, u in zip("XY", (x, y), strict=True):
        assert marks[tag + arm] == [front[u, h], front[h, u]]
    return sum(counts.values())


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    results = {}
    raw = decompress((HERE / "bids.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "429d905f04e611f4305e0616d9160593e4f910195426469a54cef80d55df1648"
    )
    for lab, extra in zip(data, json.loads(raw), strict=True):
        chart = {int(k): v for k, v in lab["chart"].items()}
        sites = lab["sites"]
        series = {}
        for arm in ("free", "F", "Y"):
            run = lab["runs"][arm]
            assert set(run["bills"]) == {"24", "88"}
            assert set(extra[arm]) == {str(t) for t in (*range(25, 33), 87)}
            run["bills"].update(extra[arm])
            books = {int(k): bytes.fromhex(v) for k, v in run["words"].items()}
            series[arm], bills, cross, delay = observe(chart, sites, lab, arm, books)
            total = replay(sites, chart, arm, run, lab["marks"])
            results[sites[0], arm] = bills, cross, delay, total
        first, second = series["free"]
        for arm, k in [("F", 1), ("Y", 3)]:
            assert series[arm] == (first, second[k:] + second[:k])
    assert len(results) == 6
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, entry in check().items():
        print(name, entry)
