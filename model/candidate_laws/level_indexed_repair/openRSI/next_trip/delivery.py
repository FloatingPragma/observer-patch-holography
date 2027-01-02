"""Read the two local post books and check the unmarked flight on the same bank."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("post.py")))
F, load, readers = P["F"], P["load"], P["READERS"]
TURNS = 16
CLEAR = bytes(w & 231 for w in range(256))
SWAP = bytes((w & 231) | ((w & 8) << 1) | ((w & 16) >> 1) for w in range(256))


def prefixes(book, missing=False):
    """Index the cumulative OR by receipts, including zero as an empty prefix."""
    base = 6 * (TURNS - int(missing))
    assert base <= len(book) <= 6 * TURNS
    kinds = book.translate(P["ROUTE"])
    for start in range(0, len(book), 6):
        block = kinds[start : start + 6]
        assert len(set(block)) == len(block) and max(block) < 6
        assert sum(x < 3 for x in block) * 2 == len(block)
    history = [0]
    paid = 0
    last = None
    for w in book:
        slot, bits = w & 7, (w >> 3) & 3
        if slot >= 3:
            history.append(history[-1] | bits)
        else:
            assert paid + 1 < len(history) and bits == history[-1]
            assert last is None or slot == (last + 1) % 3
            last = slot
            paid += 1
    assert paid == len(history) - 1
    return history


def deficient(sites, previous, active, omit=228):
    """Reconstruct the last underfunded turn from earlier books alone."""
    sink = load(P["R"]["CUT"] / "books-202-1500.json.gz")["sink"]
    grants = P["boundary"](sites, sink)
    assert grants[0] == 228 and grants.count(omit) >= 1
    grants.remove(omit)
    near = {h: row["near"] for h, row in sites.items()}
    contacts = {
        h: [(v, None if v == sink else 3 + sites[v]["priority"].index(h)) for v in ns]
        for h, ns in near.items()
    }
    source = load(P["R"]["FRESH"] / "books.json.gz")["1522"]["arms"]
    starts = {}
    for k, m in sorted(active):
        if k not in starts:
            starts[k] = F["P"]["prepare"](1522, source[k]["source"])
        last = starts[k].copy()
        for h, raw in previous[k, m].items():
            for w in bytes.fromhex(raw):
                if w & 7 < 3:
                    last[int(h)] = w
        before = {h: w & 7 for h, w in last.items()}
        # Sequential settlement gives the same issue totals by least action.
        end = before.copy()
        count = Counter()
        for h in grants:
            while h != sink:
                count[h] += 1
                end[h] = (end[h] + 1) % 3
                h = near[h][end[h]]
        changed = sum(end[h] != before[h] for h in end)
        assert changed > 0
        if omit == 228:
            assert changed == 1
        raw = F["P"]["release"](226, end, contacts, sink)
        book = {str(h): row.hex() for h, row in raw.items()}
        answer = F["read_trip"](sites, sink, 226, book)
        yield (k, m), (changed, P["digest"](book), answer, [count[h] for h in readers])


def without_prior(name, views, answers):
    """Count menus resolved exactly and best possible hits under equal weights."""
    cells = defaultdict(list)
    for v, view in views.items():
        cells[view].append(v)
    solved = best = 0
    example = None
    for group in cells.values():
        sizes = Counter(answers[v] for v in group)
        solved += len(group) if len(sizes) == 1 else 0
        best += max(sizes.values())
        if len(sizes) > 1 and example is None:
            a = group[0]
            example = a, next(v for v in group if answers[v] != answers[a])
    print(
        name,
        "classes",
        len(cells),
        "resolved trials",
        solved,
        "best hits",
        best,
        "conflict",
        example,
    )
    return len(cells), solved, best


def compare(name, histories, active, pairs, codes):
    """Keep the 590 prior classes fixed. Refit a decoder at each prefix."""
    first = {v: row.index(codes[v]) for v, row in histories.items()}
    print(
        name,
        "first final OR, zero includes blanks",
        Counter(first.values()),
        "ambiguous",
        Counter(first[v] for v in active),
    )
    exact, sufficient = [], []
    for n in range(3 * TURNS + 1):
        errors = Counter(
            (histories[a][n] == histories[b][n], equal) for a, b, equal in pairs
        )
        if not errors[True, False]:
            sufficient.append(n)
            if not errors[False, True]:
                exact.append(n)
    n = {226: 6, 389: 7}[name]
    assert max(first.values()) == n
    assert exact == sufficient == list(range(n, 3 * TURNS + 1))
    print(
        name,
        "first sufficient",
        sufficient[0],
        "first exact",
        exact[0],
        "exact from",
        1 + max(set(range(3 * TURNS + 1)) - set(exact)),
    )


def compare_short(sites, previous, answers, active, books, trips):
    """Fourth turn, with and without the payment to 707."""
    predicted = dict(deficient(sites, previous, active, 707))
    changed, seen, totals = set(), set(), Counter()
    for k, m, (full, less) in load(P["OUT"].with_name("post4.json.gz")):
        v = k, m
        assert v in active and v not in seen
        seen.add(v)
        digest = P["digest"](trips[k][str(m)]["226"])
        assert full == ["send", [w[:24].hex() for w in books[v]], 0, digest]
        hands, route, answer, counts = predicted[v]
        assert less[0] == "707" and less[2:] == [hands, route]
        for w, ref, n in zip(map(bytes.fromhex, less[1]), books[v], counts, strict=True):
            assert w[:18] == ref[:18] and len(w) == 18 + 2*n
        totals[route != digest, answer != answers[v]] += 1
        if answer != answers[v]:
            changed.add(v)
            stays = () if k == "0/0" else (450, 328)
            assert answers[v] == ((), stays, None)
            assert answer == ((181, 277, 191), stays, None)
            assert counts == [0, 3]
            assert hands == {51: 52, 103: 50, 105: 49}[m]
    assert seen == active
    assert changed == {(k, m) for k in ("0/0", "1/0") for m in (51, 103, 105)}
    assert totals == {(False, False): 14, (True, False): 24, (True, True): 6}
    print("Withhold at 707, changed (path, answer)", totals)


def local_views(groups, previous, answers, books, codes):
    """What can the two endpoints actually learn from all their local entries?"""
    source = load(P["R"]["FRESH"] / "books.json.gz")["1522"]["arms"]
    views = {}
    for v, pair in books.items():
        k, _ = v
        prior = (source[k]["source"], previous[v])
        views[v] = tuple(
            tuple(bytes.fromhex(b.get(str(h), "")).translate(CLEAR) for b in prior)
            + (paid,)
            for h, paid in zip(readers, pair, strict=True)
        )
    reduced = {
        (balance, tuple((i, bytes.fromhex(w).translate(CLEAR)) for i, w in cells))
        for balance, cells in groups
    }
    assert len(reduced) == len(groups) == 590
    for j, h in enumerate(readers):
        cells = {v: r[j] for v, r in views.items()}
        result = without_prior(f"Local entries {h}", cells, answers)
        assert result == [(26, 46, 486), (24, 115, 398)][j]
    result = without_prior("Local entries jointly", views, answers)
    assert result == (43, 230, 518)
    x, y = ("0/0", 45), ("0/0", 185)
    assert views[x] == views[y] and answers[x] != answers[y]
    print("Same earlier entries", answers[x], answers[y])
    assert len(set(answers.values())) == 17
    bare = {v: tuple(w.translate(CLEAR) for w in ws) for v, ws in books.items()}
    pairs = [(a, b) for g in groups.values() for a, b in combinations(g, 2)]
    for data in (codes, books):
        assert all((data[a] == data[b]) == (answers[a] == answers[b]) for a, b in pairs)
    same = Counter((bare[a] == bare[b], answers[a] == answers[b]) for a, b in pairs)
    assert same == {(True, True): 50, (False, False): 38, (True, False): 12}
    refined = defaultdict(set)
    for i, group in enumerate(groups.values()):
        for v in group:
            refined[i, bare[v]].add(answers[v])
    assert len(refined) == 598 and max(map(len, refined.values())) == 3


def check():
    for name, reference in (
        ("post.json.gz", "0a2a146dca32891a6ea318d0484ac3e061a1bb6cca74a7d833e22a79d5666637"),
        ("post4.json.gz", "9e181201701e0695c161f2d4a93f483a3622cb7d6fa248d5dd279f0a0c92e61a"),
    ):
        assert sha256(decompress(P["OUT"].with_name(name).read_bytes())).hexdigest() == reference
    sites, groups, previous, answers, codes = P["design"]()
    pairs = [
        (a, b, answers[a] == answers[b])
        for g in groups.values()
        for a, b in combinations(g, 2)
    ]
    active = {v for a, b, same in pairs if not same for v in (a, b)}
    assert len(active) == 44
    trips = load(P["ENV"] / "flight/trips.json.gz")
    short = dict(deficient(sites, previous, active))
    messages, books = {}, {}
    contrast = Counter()
    for k, m, tests in load(P["OUT"]):
        v = k, m
        assert v in previous and v not in books
        digest = P["digest"](trips[k][str(m)]["226"])
        modes = ["send"]
        if v in active:
            modes.extend(["reverse", "swap", "silent", "missing"])
        assert [t[0] for t in tests] == modes
        for mode, rows, changed, actual in tests:
            both = tuple(map(bytes.fromhex, rows))
            assert len(both) == 2
            miss = mode == "missing"
            history = tuple(prefixes(w, miss) for w in both)
            target = {"silent": 0, "swap": (0, 2, 1, 3)[codes[v]]}.get(mode, codes[v])
            assert all(q[-1] == target for q in history)
            if miss:
                altered, predicted, answer, counts = short[v]
                assert (changed, actual) == (altered, predicted)
                for w, ref, n in zip(both, books[v], counts, strict=True):
                    base = 6 * (TURNS - 1)
                    assert w[:base] == ref[:base] and len(w) == base + 2 * n
                contrast[actual != digest, answer != answers[v], both != books[v]] += 1
                continue
            assert changed == 0 and actual == digest
            if mode == "send":
                books[v], messages[v] = both, history
            else:
                table = {"reverse": bytes(range(256)), "silent": CLEAR, "swap": SWAP}[
                    mode
                ]
                assert both == tuple(w.translate(table) for w in books[v])
    assert books.keys() == answers.keys()
    local_views(groups, previous, answers, books, codes)
    assert contrast == {(False, False, False): 32, (False, False, True): 12}
    compare_short(sites, previous, answers, active, books, trips)
    print("Omitted grant, changed (route, answer, local post books)", contrast)
    for i, h in enumerate(readers):
        rows = {v: q[i] for v, q in messages.items()}
        assert max(q.index(codes[v]) for v, q in rows.items()) <= (9, 10)[i]
        compare(h, rows, active, pairs, codes)
        without_prior(h, {v: w[i] for v, w in books.items()}, answers)
    assert without_prior("Final OR", codes, answers) == (4, 0, 207)
    assert without_prior("Both signed post books", books, answers) == (36, 222, 510)
    without_prior(
        "Both, two bits removed",
        {v: tuple(w.translate(CLEAR) for w in ws) for v, ws in books.items()},
        answers,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
