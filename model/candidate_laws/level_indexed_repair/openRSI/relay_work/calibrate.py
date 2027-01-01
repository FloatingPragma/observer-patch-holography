"""Compare the 1,296 openings and use a second registration on matched releases."""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "recurrence.py"))
R = run_path(str(HERE / "check.py"))
Z, W, D, P, IDS = (R[k] for k in ("Z", "W", "D", "P", "IDS"))
OTHERS = run_path(str(HERE / "others.py"))["others"]
WITNESSES = run_path(str(HERE / "register.py"))["witnesses"]
WORKERS = (38, 3)


def passive():
    out = {}
    for pr, pair, h, prep, init, bills, tests in D["records"]():
        if prep not in (1, 2):
            continue
        for first, test in zip((40, 19), tests, strict=True):
            out[pr, tuple(pair), tuple(h), first, prep] = test
    assert len(out) == 1296
    return out


def partner(pr, raw):
    # Only the second and third receipts will be used, but replay both lists.
    slots = P["slots"](pr)
    words = tuple(map(bytes.fromhex, raw))
    sent = defaultdict(deque)
    carried = {u: (0, 0) for u in IDS}
    orders = {u: 0 for u in IDS}
    marks = {u: [] for u in WORKERS}
    left = sum(map(len, words))
    while left:
        old = left
        for i, u in enumerate(IDS):
            while orders[u] < len(words[i]):
                d = words[i][orders[u]]
                if d < 3:
                    v = P["NEAR"][i][d]
                    if v != 42:
                        sent[u, v].append(carried[u])
                else:
                    q = sent[slots[u][d-3], u]
                    if not q:
                        break
                    x, y = q.popleft()
                    a, b = carried[u]
                    carried[u] = max(x, a) + (u == 38), max(y, b) + (u == 3)
                    if u in WORKERS:
                        marks[u].append(carried[u][int(u == 38)])
                orders[u] += 1
                left -= 1
        assert left < old
    assert not any(sent.values())
    return [marks[u] for u in WORKERS]


def checked(row, amount=5):
    pr, pair, h, first, prep, m, at, raw, reports, bought = row
    pair = tuple(pair)
    key = pr, pair, tuple(h), first, prep
    assert len(bought) == 1
    u = pair[1]
    i = IDS.index(u)
    book = bytes.fromhex(raw[i])
    assert book[at-1] >= 3 and book[at] < 3
    last = max(k for k in range(at) if book[k] < 3)
    n = sum(v < 3 for v in book[:at])
    assert last + 1 - n < m <= at - n
    q = min(3, int(prep == 2) + at - 2*n - 1)
    assert q in (1, 2)
    doors = tuple((h[i]+n+j) % 3 for j in range(3))
    assert bought[0] == [
        [0]*q + [1]*(3-q), R["signed_job"](P["slots"](pr), 0, u, (), doors)
    ]
    expected, grants = Z["S"]["trial"](key[:4], pair[prep-1], (amount, 0), threshold=m)
    assert expected == tuple(map(bytes.fromhex, raw))
    assert [(u, amount, at)] == [g for batch in grants.values() for g in batch if g[0] == u]
    assert reports == Z["C"]["reports"](pr, expected)
    return key, q, last, book[:at]


def runs():
    prices = defaultdict(dict)
    others = set(OTHERS(D))
    domain = {(*k, prep, m) for k in others for prep in (1, 2) for m in (46, 47, 48)}
    tests = {}
    counts = Counter()
    for row in R["load"]("others"):
        key, q, last, prefix = checked(row)
        m = row[5]
        domain.remove((*key, m))
        sales = prices[key]
        assert sales.setdefault(prefix, q) == q
        if m == 48:
            prev = max((p for p in sales if len(p) < len(prefix)), key=len)
            assert prefix.startswith(prev) and len(prev) <= last
            assert all(v < 3 for v in prefix[len(prev):last+1])
            _, bits = W["arrivals"](row[7], key[0], key[1])
            counts[sales[prev], q, R["response"](bits)] += 1
            if key in set(WITNESSES()):
                assert (sales[prev], q) == (1, 2)
            tests[key] = row[6:]
    assert not domain and len(tests) == 1256
    print("Outside", counts, flush=True)
    assert counts == {(1, 1, 8): 532, (1, 1, 4): 324, (1, 2, 8): 216, (1, 2, 4): 184}
    for row in R["load"]("source"):
        if row[5] == 48:
            key, *_ = checked(row)
            assert key not in tests
            tests[key] = row[6:]
    assert len(tests) == 1296
    return tests


def label(key, books, reports, size=None):
    pr, pair, h, first, prep = key
    omit = D["outside"](pair)[3:5]
    words = tuple(w for u, w in zip(IDS, books, strict=True) if u not in omit)
    if size is not None:
        assert min(map(len, words)) >= 2*size and min(map(len, reports)) >= size
        words = tuple(w[:2*size] for w in words)
    return pr, pair, first, words, tuple(tuple(row[:size]) for row in reports)


def early(key):
    # Construct the lookup before the intervention. Arrival flags trace paths
    # in the signed books. They are never sent by the native instrument.
    pr, pair, doors, first, prep = key
    worker = pair[1]
    sites = (19, 40, 38, 3)
    balance = tuple(
        0 if u in (40, 19) else int(u not in pair or u == pair[prep-1])
        for u in IDS
    )
    state = balance, doors
    group = [u for u in IDS if u not in D["outside"](pair)[3:5]]
    slots = P["slots"](pr)
    flags = {u: 0 for u in IDS}
    seen = {u: [0]*4 for u in IDS}
    pages = {u: bytearray() for u in IDS}
    reports = {u: [] for u in sites}
    arrival, restricted = None, None

    def add(u, value):
        pages[u].append(value)
        if len(pages[u]) == 20 and u in group:
            flags[u] |= 257 << group.index(u)

    for step in range(160):
        state, issues, received = V["half"](state, first + step, pr)
        # Match a distinct sender to each incoming contact. Carry only its
        # prior entries through that issue, even for consecutive payments.
        sent = {}
        for i, u in enumerate(IDS):
            for d in issues[i]:
                add(u, d)
                v = P["NEAR"][i][d]
                if v != 42:
                    # Low bits allow all paths, high bits only the six readers.
                    sent[u, v] = flags[u] if u in group and v in group else flags[u] & 255
        for v, senders in zip(IDS, received, strict=True):
            for u in senders:
                add(v, 3 + slots[v].index(u))
                flags[v] |= sent.pop((u, v))
                seen[v] = list(map(max, seen[v], seen[u]))
                if v in sites:
                    i = sites.index(v)
                    seen[v][i] += 1
                    reports[v].append(seen[v][i ^ 1])
                    if i < 2 and len(reports[v]) == 20:
                        flags[v] |= 257 << (6 + i)
                    if v == worker and flags[v] & 255 == 255 and arrival is None:
                        arrival = len(reports[v])
                    if v == worker and flags[v] >> 8 == 255 and restricted is None:
                        restricted = len(reports[v])
        assert not sent
        if len(reports[worker]) >= 48:
            break
    assert 48 <= len(reports[worker]) <= 49
    books = [pages[u].hex() for u in IDS]
    front = [reports[40], reports[19]]
    return books, front, tuple(reports[worker][:3]), (arrival, restricted)


def dictionary(domain):
    table, arrivals, limited = {}, Counter(), Counter()
    for key in domain:
        books, front, head, arrival = early(key)
        data = label(key, books, front, 20)
        assert (data, head[2]) not in table
        table[data, head[2]] = key, books, front, head
        arrivals[arrival[0]] += 1
        limited[arrival[1]] += 1
        assert arrival[0] <= arrival[1]
    print("First worker receipt with paths from all eight prefixes", arrivals, flush=True)
    assert arrivals == {30: 208, 31: 512, 32: 346, 33: 200, 34: 30}
    assert limited == {30: 162, 31: 558, 32: 196, 33: 268, 34: 112}
    assert len(table) == 1296
    return table



def groups(items, size, extra):
    result = defaultdict(list)
    for key, (quiet, mark, starts) in items.items():
        result[label(key, *quiet, size), extra(mark)].append(key)
    both = [v for v in result.values() if len({items[k][2] for k in v}) > 1]
    return len(result), both


def response(tests, passive_books):
    controls, items = {}, {}
    for pr, pair, h, first, prep, who, amount, at, raw, f, buy in R["load"]("register"):
        key = pr, tuple(pair), tuple(h), first, prep
        if amount != 5:
            assert who == [40, 19] and (key, amount) not in controls
            checked([pr, pair, h, first, prep, 48, at, raw, f, buy], amount)
            controls[key, amount] = raw, f
            continue
        assert tuple(who) == WORKERS and key not in items
        old_at, orig, reports, sales = tests[key]
        assert (at, raw, buy) == (old_at, orig, sales)
        assert f == partner(pr, raw)
        quiet = passive_books[key]
        assert label(key, *quiet, 20) == label(key, raw, reports, 20)
        mark = tuple(f[who.index(pair[1])][:3])
        assert len(mark) == 3
        _, bits = W["arrivals"](raw, pr, pair)
        items[key] = quiet, mark, R["response"](bits)
    assert set(tests) == set(passive_books) == set(items)
    assert set(controls) == {(key, a) for key in WITNESSES() for a in (1, 2, 3, 4, 6)}
    return items, controls


def compare(items):
    def plain(f):
        return 0

    def bit(f):
        return f[1] >= 3

    full, conflicts = groups(items, None, plain)
    assert full == 1252 and len(conflicts) == 4 and all(len(v) == 2 for v in conflicts)
    assert {k for v in conflicts for k in v} == set(WITNESSES())
    assert Counter(Counter(label(k, *data[0]) for k, data in items.items()).values()) == {
        1: 1208, 2: 44
    }
    assert len(groups(items, None, lambda f: f[0])[1]) == 4
    assert groups(items, 20, bit) == (1258, [])
    assert groups(items, 20, lambda f: f[1]) == (1294, [])
    assert groups(items, 20, lambda f: f[2]) == (1296, [])
    short, unresolved = groups(items, 19, bit)
    print("19 entries", short, "conflicts", len(unresolved), flush=True)
    assert (short, len(unresolved)) == (1256, 2)
    assert groups(items, 19, lambda f: f[2])[0] < 1296
    for pair in conflicts:
        for key in pair:
            _, f, u = items[key]
            assert (f, u) in (((0, 2, 2), 4), ((0, 3, 3), 8))
    return conflicts


def contrast(items, conflicts, tests, controls):
    for pair in conflicts:
        pair = sorted(pair, key=lambda k: items[k][2])
        raw_a, raw_b = [tests[k][1] for k in pair]
        at, sales = zip(*[(tests[k][0], tests[k][3]) for k in pair], strict=True)
        assert at[0] == at[1] and sales[0] == sales[1]
        pr, sources, _, first, prep = pair[0]
        assert prep == 2
        worker = IDS.index(sources[1])
        assert raw_a[worker] == raw_b[worker]
        for amount in range(7):
            measured = []
            for key in pair:
                if amount == 0:
                    raw, f = items[key][0]
                elif amount == 5:
                    raw, f = tests[key][1:3]
                else:
                    raw, f = controls[key, amount]
                rel, bits = W["arrivals"](raw, pr, sources)
                measured.append((R["response"](bits), bits, rel, f))
            (x, a, ra, fa), (y, b, rb, fb) = measured
            assert (x, y) == ((8, 8), (8, 4), (4, 8))[amount % 3]
            if amount == 5:
                assert ra[:67] == rb[:67] and ra[67] != rb[67]
                assert a[:70] == b[:70] and a[70] != b[70]
            if amount == 6:
                assert a == b and fa == fb and ra != rb


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    ordinary = passive()
    table = dictionary(ordinary)
    tests = runs()
    items, controls = response(tests, ordinary)
    for key, ((books, f), mark, starts) in items.items():
        decoded, prefix, reports, head = table[label(key, books, f, 20), mark[2]]
        assert decoded == key and mark == head
        at, raw, active, _ = tests[key]
        assert len(prefix[IDS.index(key[1][1])]) == 2 * at
        for words, carried in ((books, f), (raw, active)):
            assert all(b.startswith(w) for w, b in zip(prefix, words, strict=True))
            assert all(t[:len(r)] == r for r, t in zip(reports, carried, strict=True))
    conflicts = compare(items)
    contrast(items, conflicts, tests, controls)
    print("Four pairs distinguished. All 1,296 placements checked.")
