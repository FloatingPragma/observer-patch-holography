"""Forecast the solitary releases from signed plural payment books after erasing every visit."""

from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = range(38)


def project():
    """Keep the shared opening, contact chart, grants and final signed words."""
    b = run_path(str(HERE / "read.py"))
    pre, near, order = b["inputs"]()
    raw, _, _, batches = b["data"](
        "pairs.json.gz",
        "3d41d88bcdee6a39350d946f790fce32c646de513f9db78de744cde4584cec15",
    )
    assert list(map(bytes.fromhex, raw)) == pre[5007]
    return dict(
        opening=raw,
        contacts=near,
        priority=order,
        trials=[[row[0], row[2]] for row in batches],
    )


def opening_packets(words, near, order):
    """Read the two stamps and ten pages from the settled books in causal order.

    All five initial bits are on the first lane. Its first outgoing entries
    precede any intake at that worker. The other lane opens unmarked.
    """
    pairs = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
    holds = [w[0] >> 3 if u % 2 == 0 else 0 for u, w in enumerate(words)]
    assert sorted(x for x in holds if x) == [1, 2, 4, 8, 16]
    assert all(words[u][0] % 8 < 3 for u in range(0, 38, 2))
    ticks = [0] * 38
    stamps = [[0, 0] for _ in S]
    pages = [[0] * 10 for _ in S]
    cursor = [0] * 38
    mail = defaultdict(deque)
    while True:
        progress = False
        for v, w in enumerate(words):
            if cursor[v] == len(w):
                continue
            x = w[cursor[v]]
            d = x % 8
            if d < 3:
                assert x >> 3 == holds[v]
                dest = near[v][d]
                if dest != 40:
                    mail[v, dest].append((holds[v], stamps[v].copy(), pages[v].copy()))
            else:
                assert d < 6
                u = order[v][d - 3]
                if not mail[u, v]:
                    continue
                label, a, b = mail[u, v].popleft()
                assert x >> 3 == label
                ticks[v] += 1
                joined = holds[v] | label
                if holds[v] != joined and joined in pairs:
                    k = pairs.index(joined)
                    assert not pages[v][k]
                    pages[v][k] = (ticks[v] << 32) | (v + 1)
                holds[v] = joined
                pages[v] = [
                    left or right for left, right in zip(pages[v], b, strict=True)
                ]
                stamps[v] = list(map(max, zip(stamps[v], a, strict=True)))
                if v in (0, 11):
                    stamps[v][int(v == 11)] = ticks[v]
            progress = True
            cursor[v] += 1
        if not progress:
            break
    assert not any(mail.values()) and cursor == list(map(len, words))
    assert holds == [31] * 38
    assert sum(ticks) == 3132
    return stamps, pages


def infer(initial, near, order, known, pages, grant, words):
    """Intersect decisions across all divisions compatible with the signed words.

    The search allows inconsistent decisions on repeated histories. This
    enlarges the set. A next outgoing entry still requires a send at the
    first opportunity because a silent visit leaves no local memory.
    """
    words = [bytes.fromhex(w) for w in words]
    assert len(words) == 38
    for u, w in enumerate(words):
        door = (initial[u][-1] % 8 + 1) % 3
        for x in w:
            assert 248 <= x <= 253
            if x % 8 < 3:
                assert x == 248 + door
                door = (door + 1) % 3
    n = 0

    def solve(parity, stocks, idx, ticks, marks, pp, hist, idle):
        nonlocal n
        if idle == 2:
            if any(idx[u] != len(words[u]) for u in S):
                return None
            n += 1
            return set()
        common = None
        quiet = []
        pay = []
        opts = []
        for u in range(parity, 38, 2):
            w, j = words[u], idx[u]
            if j >= len(w) or w[j] % 8 >= 3:
                quiet.append((hist[u], 0))
                continue
            length = 0
            while (
                length < min(stocks[u], 3)
                and j + length < len(w)
                and w[j + length] % 8 < 3
            ):
                length += 1
            pay.append(u)
            opts.append(range(1, length + 1))
        for ns in product(*opts):
            # Apply all issues before delivering to the opposite lane.
            pos = idx.copy()
            bal = stocks.copy()
            t = ticks.copy()
            m = marks.copy()
            p = pp.copy()
            h = hist.copy()
            incoming = {}
            extra = set(quiet)
            for u, num in zip(pay, ns):
                extra.add((h[u], num))
                for _ in range(num):
                    d = words[u][pos[u]] % 8
                    dest = near[u][d]
                    pos[u] += 1
                    bal[u] -= 1
                    h[u] += (d,)
                    if dest != 40:
                        incoming.setdefault(dest, set()).add(u)
            ok = True
            for v, sent in incoming.items():
                for slot, u in enumerate(order[v]):
                    if u not in sent:
                        continue
                    if pos[v] == len(words[v]) or words[v][pos[v]] != 251 + slot:
                        ok = False
                        break
                    pos[v] += 1
                    bal[v] += 1
                    t[v] += 1
                    h[v] += ((slot + 3, m[u], p[u]),)
                    a, b = map(max, zip(m[v], m[u]))
                    m[v] = (t[v] if v == 0 else a, t[v] if v == 11 else b)
                    p[v] = tuple(a or b for a, b in zip(p[v], p[u]))
                if not ok:
                    break
            if ok:
                later = solve(1 - parity, bal, pos, t, m, p, h, 0 if ns else idle + 1)
                if later is not None:
                    later.update(extra)
                    if common is None:
                        common = later
                    else:
                        common.intersection_update(later)
        return common

    common = solve(
        0,
        [1 + (i in grant) for i in S],
        [0] * 38,
        [(len(w) - 3) // 2 for w in initial],
        list(map(tuple, known)),
        list(map(tuple, pages)),
        [(i, i in grant) for i in S],
        0,
    )
    return common, n


def forecast(data):
    initial = list(map(bytes.fromhex, data["opening"]))
    near, order = data["contacts"], data["priority"]
    known, pages = opening_packets(initial, near, order)
    rows = data["trials"]
    assert [tuple(g) for g, _ in rows] == [*combinations(S, 2), (3, 4, 6)]
    assert len(initial) == len(known) == len(pages) == len(near) == len(order) == 38
    for u, w in enumerate(initial):
        assert sum(x % 8 >= 3 for x in w) == (len(w) - 3) // 2
        assert w[-1] % 8 < 3
        assert len(set(near[u])) == 3
        assert all(v == 40 or (v in S and u % 2 != v % 2) for v in near[u])
        assert sorted(v for v in order[u] if v >= 0) == [v for v in S if u in near[v]]
    # Delete one working receipt from the first pair.
    g, w = rows[0]
    bad = w.copy()
    u, j = next(
        (i, j)
        for i, a in enumerate(w)
        for j, x in enumerate(bytes.fromhex(a))
        if x % 8 >= 3
    )
    bad[u] = w[u][: 2 * j] + w[u][2 * j + 2 :]
    args = initial, near, order, known, pages
    assert infer(*args, g, bad) == (None, 0)

    table = {}
    counts = Counter()
    for grant, words in rows:
        common, n = infer(*args, grant, words)
        assert n >= 1
        if len(grant) == 3:
            assert n == 2
            pairs = set(table)
        else:
            counts[n] += 1
        for key, val in common:
            assert table.setdefault(key, val) == val
    print("Pair divisions", sorted(counts.items()), "triple", n)
    print("Decisions from pairs and with triple", len(pairs), len(table))
    assert counts == {1: 368, 2: 288, 4: 43, 8: 4}
    assert len(pairs) == 15454 and len(table) == 15507

    # In this mode compare sees no visit log, training word or solo trial.
    compare = run_path(str(HERE / "history.py"))["compare"]
    wanted = set()
    gaps = []
    output = []
    for source in S:

        def ask(key, unused, balance, k):
            assert unused is None
            value = table[key]
            if key not in pairs:
                gaps.append((source, k, key))
            assert (balance, value) in ((1, 0), (2, 1))
            wanted.add(key)
            return value

        seq, packets = compare(initial, near, order, (known, pages), [source], ask)
        output.append(([w.hex() for w in seq], packets))

    assert Counter(table[k] for k in wanted) == {0: 622, 1: 741}
    missing = wanted - pairs
    (key,) = missing
    assert key[:2] == (25, False) and len(key) == 4 and key[2][:2] == (4, (102, 99))
    assert key[3] == 2 and table[key] == 0 and gaps == [(9, 43, key)]
    assert [x % 8 for x in bytes.fromhex(rows[-1][1][25])] == [4, 2, 3, 0, 5, 1]
    assert order[25][1] == 26 and near[25][2] == 8 and near[25][0] == 26
    print("Solo decisions", len(wanted), "quiet", 622, "paying", 741)
    print("Without triple first unknown at 25 on release 9. With triple", table[key])
    print(
        "38 solo forecasts",
        sha256(json.dumps(output, separators=(",", ":")).encode()).hexdigest(),
    )
    return (output, known, pages, key)


def controls(data, known, pages, critical):
    """Check existence and the alternative on pairs only, after all forecasts."""
    initial = list(map(bytes.fromhex, data["opening"]))
    compare = run_path(str(HERE / "history.py"))["compare"]
    args = initial, data["contacts"], data["priority"], (known, pages)
    hits = []
    for grant, words in data["trials"]:

        def original(key, _, s, k):
            if key == critical:
                hits.append((grant, k))
            return min(3, max(0, s - 1))

        seq, _ = compare(*args, grant, original)
        assert [w.hex() for w in seq] == words
    assert hits and all(g == [3, 4, 6] for g, k in hits)
    print("Reference response fits all training words. Critical visits", hits)

    # A rival makes its first additional issue on the critical history.
    # Stop after both payments and receipts. Do not assume later clearance.
    class Cut(Exception):
        pass

    issue = []
    balances = {}

    def rival(key, _, s, k):
        u = key[0]
        if k == 44:
            balances[u] = s
        if k == 45:
            raise Cut
        if key == critical:
            assert k == 43 and s == 1
            n = 1
        else:
            n = min(3, max(0, s - 1))
        if k == 43:
            issue.extend([u] * n)
        return n

    try:
        compare(*args, [9], rival)
    except Cut:
        assert issue == [5, 25] and balances[8] == balances[26] == 2
    else:
        raise AssertionError("Missing alternative")
    print("Rival on release 9 pays from 5 and 25. Both 8 and 26 can respond.")


def validate(data, predicted):
    predicted, known, pages, critical = predicted
    verify = run_path(str(HERE / "read.py"))["verify"]
    books = verify(
        [list(map(bytes.fromhex, seq)) for seq, _ in predicted],
        list(map(bytes.fromhex, data["opening"])),
    )
    assert (books["known"], books["pages"]) == (known, pages)
    assert [packets for _, packets in predicted] == [f[2] for f in books["flights"]]
    print("All 38 books and carried marks and pages match.")
    controls(data, known, pages, critical)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--export", type=Path, help="write training inputs only")
    options.add_argument(
        "--predict", type=Path, help="use exported inputs without access to the archive"
    )
    parser.add_argument(
        "--save", type=Path, help="write every predicted word and packet with --predict"
    )
    args = parser.parse_args()
    if args.save and not args.predict:
        parser.error("--save requires --predict")
    if args.export:
        with args.export.open("x") as f:
            json.dump(project(), f, separators=(",", ":"))
    elif args.predict:
        output, *_ = forecast(json.loads(args.predict.read_text()))
        if args.save:
            with args.save.open("x") as f:
                json.dump(output, f, separators=(",", ":"))
    else:
        data = project()
        validate(data, forecast(data))
