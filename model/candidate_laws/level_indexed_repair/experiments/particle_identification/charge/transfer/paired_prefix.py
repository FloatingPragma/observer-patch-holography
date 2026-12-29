"""Identify the excess from local prefixes without assuming a length for a silence."""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "paired_stock.py"))
live = run_path(str(HERE / "paired_window.py"))
near, inside = lab["near"], lab["inside"]
adjacent = {u: min({w for v in near(u) for w in near(v)} & set(inside) - {u})
            for u in inside}


def fits(reports, hidden, budget):
    """False rules the budget out. True leaves it undecided."""
    # The unobserved centres have three working contacts apiece.
    assert len(budget) == len(hidden) and set(hidden) <= set(inside)
    addresses = sorted(set().union(*(near(u) for u in hidden)))
    paths = [tuple(addresses.index(v) for v in near(u)) for u in hidden]
    witnesses = []
    for v in addresses:
        book, (doors, payers) = reports[v]
        visible = {k + 3: 1 << hidden.index(u) for k, u in enumerate(payers) if u in hidden}
        returns = [1 << hidden.index(u) if u in hidden else 0 for u in doors]
        witnesses.append((book, visible, returns))

    @cache
    def replies(i, pos, need):
        book, visible, returns = witnesses[i]
        j = pos
        while j < len(book) and book[j] >= 3:
            j += 1
        if j == len(book):
            return None
        free = 3 + sum(1 if z >= 3 else -1 for z in book[:pos])
        observed = sum(visible.get(x, 0) for x in book[pos:j])
        options = []
        # A silent visit consumes no words. A nonempty intake forces
        # at least one issue, so it ends at the next recorded debit.
        if not need and free == 0:
            options.append((pos, 0))
        if observed == need:
            end = j + min(3, free + j - pos)
            if end > len(book):
                return None
            if all(x < 3 for x in book[j:end]):
                options.append((end, sum(returns[x] for x in book[j:end])))
        return options

    pending = [(turn, budget, (0,) * len(addresses))
               for turn in product(range(3), repeat=len(hidden))]
    seen = set()
    while pending:
        state = pending.pop()
        if state in seen:
            continue
        seen.add(state)
        turn, stock, cursors = state
        need = [0] * len(addresses)
        for k, path in enumerate(paths):
            for h in range(min(3, stock[k])):
                need[path[(turn[k] + h) % 3]] |= 1 << k
        answers = [replies(i, pos, need[i]) for i, pos in enumerate(cursors)]
        if [] in answers:
            continue
        # Never turn the end of a supplied prefix into a missed payment.
        if None in answers:
            return True
        later = tuple((t + min(3, n)) % 3 for t, n in zip(turn, stock))
        for choice in product(*answers):
            free = tuple(max(0, n - 3) + sum((bits >> i) & 1 for _, bits in choice)
                         for i, n in enumerate(stock))
            pending.append((later, free, tuple(p for p, _ in choice)))
    return False


def detect(reports):
    """Ask each of the 33 neighbourhoods independently, including on blanks."""
    gaps = lab["missing_receipts"](lab["opening"](reports, False))
    donors = {u for u, _ in gaps}
    found = {}
    for u in inside:
        if u in donors or fits(reports, (u,), (3,)):
            continue
        found[u] = 3
    for u, w in adjacent.items():
        if u in donors or u in found:
            continue
        if not any(fits(reports, (u, w), (3, n)) for n in (3, 2, 4)):
            found[u] = 5
    return gaps, found


def peak(words):
    """Largest excess a station has spent beyond its incoming payments."""
    net = high = 0
    for op in words:
        net += 1 if op < 3 else -1
        high = max(high, net)
    return high


def compare(books, roster, limit=180):
    stop = None if limit is None else 2 * limit
    limited = {s: raw[:stop] for s, raw in books.items()}
    a = lab["group"](limited, roster, lab["q"])
    b = lab["group"](limited, roster, lab["relays"])
    missing = lab["short_issues"](lab["opening"](a, True))
    high = {u for u in inside if peak(a[u][0]) > 3}
    gaps, found = detect(b)
    assert gaps == missing
    return gaps, high, found


def saturated(books, visits):
    """Laboratory control only. Never pass the visit count to the observers."""
    return {u for u in inside if sum(x < 3 for x in bytes.fromhex(books[str(u)])) == 3 * visits}


def load_run(path, digest):
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def whole():
    data = load_run(live["FILE"], "dee4340675f1e5246d5f5e67d41b5c903143456e54fdbbc046fa75ce871829bb")
    later = load_run(live["SECOND"], "c70acf0da5f890c57c60ca50833333ba93cd731560fffc0621e5770a7fb05e2c")
    roster = {str(u): (near(u), sorted(v for v in near(u)
                                       if not live["grid"]["drains"](202, v)))
              for u in lab["sites"]}
    scores = Counter()
    for seed in live["seeds"]:
        original = data[str(seed)]["traces"]
        extended = later[str(seed)]["traces"]
        for u, v in live["moves"] + list(live["alternatives"].items()):
            name = f"{seed}/{u}/{v}"
            early, late = extended[name]
            if name in original:
                assert early == original[name]
            assert set(early) == set(late) == set(roster)
            assert all(late[s].startswith(w) for s, w in early.items())
            expected = {v} if v else set()
            for limit, books, visits in ((180, early, 42), (180, late, 78), (None, late, 78)):
                gaps, high, found = compare(books, roster, limit)
                assert {h for h, _ in gaps} == ({u} if u else set())
                assert high == set(found) == ({v} if v == 33358336 else set())
                if u:
                    scores[visits, limit, name in original, bool(high)] += 1
            if u in live["alternatives"] and name in original:
                other = live["alternatives"][u]
                assert extended[name] == extended[f"{seed}/{u}/{other}"]
                assert lab["q"][other] != lab["q"][v]
                for books, visits, size in ((early, 42, 23), (late, 78, 17)):
                    tied = saturated(books, visits)
                    assert {v, other} <= tied and len(tied) == size + (u == 33358336)
                    assert all(peak(bytes.fromhex(books[str(h)])) <= 3 for h in inside)
            if v == 33358336:
                words = bytes.fromhex(early[str(v)])
                end = 92 if seed == 83601 else 80
                assert peak(words[:end - 1]) == 3 and peak(words[:end]) == 4
                assert near(v)[words[end - 1]] == 33358343
                assert found == {v: 3}
    return scores


def empty():
    rosters, rows = lab["archive"]()
    scores = Counter()
    for name, books in rows.items():
        if "/edge/" in name:
            continue
        gaps, high, found = compare(books, rosters[int(name[0])])
        if "blank" in name:
            assert not gaps and not high and not found
        else:
            _, u, v = map(int, name.split("/"))
            assert {h for h, _ in gaps} == {u}
            assert set(found) == {v} and high <= {v}
            scores[found[v], bool(high)] += 1
    assert scores == {(3, True): 2018, (5, True): 94}
    print(scores, flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--all"]):
        raise SystemExit("Enable assertions. Use --all to include the discovery runs.")
    if sys.argv[1:]:
        empty()
    print(whole())
