"""Audit the distant clock from local books. No native service or simulation dates."""

from collections import defaultdict, deque
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "read.py"))
X, T, U, Y, GUIDE, CLOCK = (L[k] for k in ("X", "T", "U", "Y", "GUIDE", "CLOCK"))
adj = L["R"]["PEERS"]
D, J = 33360925, 32670748
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
HASHES = {
    "far": "23557accd53dc6903384a7fc0bc8e11c6574478941458f93e5978397ddb802ae",
    "phases": "8309efab3038d8275afbabd4ba05e5426846b8e74089233feae9cf3285991395",
    "pages": "366b8264c38929c4d6dda904eacbf21335e66a177ec7322d1b84c57ed6e6d0b8",
    "second": "ab71fe3e64398fef09d5a1c4a2a4231f0db33144d74a9aab3bcf4958e3bf8b9f",
}


def load(name):
    raw = gzip.decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == HASHES[name]
    rows = json.loads(raw)
    assert set(rows) == {"1", "-1"}
    return rows


def alarm(word):
    # At U the descending inputs are V, D, T. The prefix ends at T.
    end = word.translate(L["STRIP"]).index(5)
    prefix = word[:end+1]
    return prefix.translate(L["STRIP"]).count(4), prefix


def report(first, pages, second=None):
    """U's D-first reader. None means unresolved. -1 means blank on the test menu."""
    count, prefix = alarm(first)
    assert prefix == first
    if not (first[-1] & 16):
        assert count == 11
        if second is None:
            return None
        assert second % 8 == 5
        return 5 if second & 16 else -1
    if count == 8:
        assert sum(bool(q) for q in pages[:2]) == 1
        assert (pages[0] or pages[1])[0] == T
        return 0 if pages[0] else 1
    assert 9 <= count <= 11
    return count - 7


def audit(opening, turns, mode, raw, budget=27, resident=0, shot=None, reverse_t=False):
    """Follow issues and matched receipts in causal order, including first-page priority."""
    books = L["decode"](raw)
    stock = {int(u): n for u, (n, _) in opening.items()}
    hand = {int(u): k for u, (_, k) in opening.items()}
    hand[J] = (hand[J] + turns) % 3
    stock[U] += resident
    stock[D] += budget
    stock[GUIDE[1]] += 1
    stock[CLOCK[1]] += 1
    stock[X] -= int(mode in ("vacant", "empty_tag"))
    assert set(books) <= set(stock)
    bits = dict.fromkeys(stock, 0)
    if mode in ("tag", "empty_tag"):
        bits[GUIDE[2]] = 1
    if shot and mode != "plain":
        bits[T], bits[GUIDE[2]] = 1, 2
        if mode != "erase":
            bits[33360919] = 4
    pages = {u: [None]*10 for u in stock}
    past = {u: {u} for u in stock}
    credits = {u: shot["start"][str(u)] if shot else 0 for u in stock}
    pending = defaultdict(deque)
    remaining = {u: deque(w) for u, w in books.items()}
    snapshots = {}
    cones = []
    while remaining:
        old_count = sum(map(len, remaining.values()))
        for u, tape in list(remaining.items()):
            mask, slot = divmod(tape[0], 8)
            assert slot < 6
            if slot < 3:
                v = adj(u)[slot]
                assert mask == bits[u] and hand[u] == slot and stock[u] > 1
                hand[u] = (slot+1) % 3
                stock[u] -= 1
                pending[u, v].append((mask, pages[u].copy(), past[u].copy()))
                if (u, v) == (T, U) and T not in snapshots:
                    # The native cut follows the entire intake. If both inputs
                    # reached T together, it may also pay Y after U.
                    end = len(books[u])-len(tape)+1
                    rest = stock[u]-1
                    assert 0 <= rest <= 1
                    assert not rest or books[u][end] % 8 == adj(T).index(Y)
                    snapshots[T] = [books[u][:end+rest].hex(), pages[u].copy()]
            else:
                flipped = (mode == "flip" or reverse_t) and u == T
                p = sorted(adj(u), reverse=not flipped)[slot-3]
                if not pending[p, u]:
                    continue
                tag, copied, origins = pending[p, u].popleft()
                assert tag == mask
                stock[u] += 1
                credits[u] += 1
                past[u].update(origins)
                joined = mask | bits[u]
                if joined != bits[u] and joined in PAIRS:
                    pages[u][PAIRS.index(joined)] = [u, credits[u]]
                bits[u] = joined
                pages[u] = [own or new for own, new in zip(pages[u], copied)]
                if u == U and U not in snapshots:
                    cones.append(origins)
                    if p == T:
                        snapshots[U] = [alarm(books[u])[1].hex(), pages[u].copy()]
            tape.popleft()
            if not tape:
                del remaining[u]
        assert sum(map(len, remaining.values())) < old_count
    assert not any(pending.values()) and all(n in (0, 1) for n in stock.values())
    if shot:
        assert shot["reply"] == {str(u): row for u, row in snapshots.items()}
    return books, cones


def turn_tests(original, phased):
    # This includes the missed forecasts. Compare the tags and the arm
    # without X to catch a clock paying for its own alarm.
    for family, data in (("far", original), ("phases", phased)):
        if family == "phases":
            assert set(data["panels"]) == {f"{i}/{j}" for i in range(2) for j in range(3)}
        else:
            assert set(data["trials"]) == {f"{i}/{j}" for i in range(2) for j in range(4)}
        for name, section in (data["panels"].items() if family == "phases" else [("0/0", data)]):
            extra, phase = map(int, name.split("/"))
            opening = section["setup"]["opening"] if family == "phases" else data["opening"]
            if family == "phases":
                assert set(section["trials"]) == ({"1", "2"} if extra else {"0", "1", "2", "3"})
                baseline = data["panels"][f"{extra}/0"]["setup"]["opening"]
                assert opening == baseline | {str(U): [0, (1-phase) % 3]}
            for key, row in section["trials"].items():
                resident, turns = (map(int, key.split("/")) if family == "far" else (0, int(key)))
                assert set(row) == {"plain", "vacant", "refill", "tag", "empty_tag"}
                assert row["plain"] == row["refill"]
                f = 7 + (0, 1, 3, 0)[turns] + extra
                end = 9 + phase - resident
                for mode, raw in row.items():
                    bare = mode in ("vacant", "empty_tag")
                    books, _ = audit(opening, turns, mode, raw, resident=resident)
                    clean = row["vacant" if bare else "plain"]
                    assert {u: w.translate(L["STRIP"]) for u, w in books.items()} == L["decode"](clean)
                    count, prefix = alarm(books[U])
                    assert count == (end if bare else min(end, max(end-3, f)))
                    assert 3 not in prefix[:-1].translate(L["STRIP"])  # No V input.
                    t = books[T].translate(L["STRIP"])
                    inputs = t[:t.index(1)]
                    assert 4 not in inputs and inputs.count(5) == int(not bare and f <= end)
                    assert 3 <= inputs.count(3)+inputs.count(5) <= 4
                    if mode == "tag":
                        assert prefix[-1] // 8 == int(f <= end)
                        assert (prefix.translate(L["STRIP"]) == alarm(L["decode"](row["vacant"])[U])[1]) == (f >= end)
    for extra, turns in ((0, range(4)), (1, (1, 2))):
        for i in turns:
            times = [alarm(L["decode"](phased["panels"][f"{extra}/{p}"]["trials"][str(i)]["plain"])[U])[0]
                     for p in range(3)]
            assert sorted(times)[1] == min(10, 7 + extra + (0, 1, 3, 0)[i])


def upstream(chart, books):
    """Stop after Y issues. The far clock and T are withheld."""
    assert U not in books and T not in books and D not in books
    assert books[X] == bytes([4, 5, 2, 0])
    path = [X, GUIDE[1]]
    cuts = {X: 4, path[1]: 1}
    while path[-1] != T:
        p, u = path[-2:]
        k = cuts.get(u, 0)
        receive, issue = books[u][k:k+2]
        assert receive == 3+chart[u][1].index(p) and issue < 3
        cuts[u] = k+2
        path.append(chart[u][0][issue])
    assert path[-2] == Y
    return path, {str(u): books[u][:n].hex() for u, n in cuts.items()}


def clock_span(s, chart, books):
    route, words = upstream(chart, {u: w for u, w in books.items() if u not in (T, U, D)})
    panel = list(s["A"]["local_passages"](chart, words, set(chart), launch=True))
    end, terms = s["A"]["trace"](panel, (GUIDE[1], X, 1), route)
    assert end == (Y, T, 1)
    return len(route)-1, terms


def compare_pages(case, budget, s, chart, cal, unit):
    add = s["add"]
    baseline = L["decode"](case["panels"]["0/0"]["trials"]["0"]["plain"]["books"])
    _, standard = clock_span(s, chart, baseline)
    cones = {}
    seen = set()
    assert set(case["panels"]) == {"0/0", "0/1", "1/0", "1/1"}
    for panel, row in case["panels"].items():
        extra, last = map(int, panel.split("/"))
        opening = row["setup"]["opening"]
        assert opening[str(U)] == [0, 2]
        assert set(row["trials"]) == {"0", "1", "2"}
        for k, runs in row["trials"].items():
            turns = int(k)
            assert set(runs) == {"plain", "vacant", "marked", "refill", "erase" if budget == 27 else "flip"}
            assert runs["refill"] == runs["marked"]
            plain = L["decode"](runs["plain"]["books"])
            length, terms = clock_span(s, chart, plain)
            excess = (0, 1, 3)[turns] + extra + last
            assert length == 10 + 2*excess
            assert cal.implies(add(add(terms, standard, -1), unit, -excess))
            for mode, shot in runs.items():
                books, past = audit(opening, turns, mode, shot["books"], budget=budget, shot=shot)
                if mode not in ("flip", "vacant"):
                    assert {u: w.translate(L["STRIP"]) for u, w in books.items()} == plain
                word, pages = shot["reply"][str(U)]
                first = bytes.fromhex(word)
                assert first == alarm(books[U])[1]
                count = alarm(first)[0]
                if mode == "plain":
                    continue
                if mode == "erase":
                    assert all(p is None or p[0] == U for p in pages)
                    continue
                assert [op // 8 for op in first if op % 8 == 4][:7] == [0]*6 + [4]
                assert count == (11 if mode == "vacant" else min(11, max(8, 7+excess)))
                second = [op for op in books[U] if op % 8 == 5][1]
                if mode == "marked":
                    ab, ac = pages[:2]
                    if excess == 0:
                        assert ab == [T, shot["start"][str(T)]+2] and ac is None
                    elif excess < 5:
                        assert ab is None and ac == [T, shot["start"][str(T)]+2]
                    else:
                        assert ab is None and ac[0] == U
                if mode == "flip":
                    assert report(first, pages, second) == (0 if excess == 1 else excess)
                    continue
                expected = -1 if mode == "vacant" else excess
                assert report(first, pages) == (expected if 0 <= expected < 5 else None)
                assert report(first, pages, second) == expected
                seen.add(expected)
                if mode == "marked" and not extra and not last:
                    cones[turns] = past
                if excess == 5:
                    assert shot["reply"][str(U)] == runs["vacant"]["reply"][str(U)]
    assert seen == set(range(-1, 6))

    early, later = [case["panels"]["0/0"]["trials"][k] for k in ("0", "1")]

    def first_clip(runs, mode):
        return runs[mode]["reply"][str(U)]

    left, right = first_clip(early, "marked"), first_clip(later, "marked")
    assert left[0] == right[0] and left[1] != right[1]
    assert first_clip(early, "plain") == first_clip(later, "plain")
    # All placements of two bits away from the interiors of the
    # unequal branches have the same possible contributors at U.
    assert cones[0][:-1] == cones[1][:-1]
    assert cones[0][-1] - cones[1][-1] == {32670725}
    assert cones[1][-1] - cones[0][-1] == {32670751, 32670744, 32670723}
    control = "erase" if budget == 27 else "flip"
    assert first_clip(early, control) == first_clip(later, control)
    if control == "flip":
        assert early[control]["books"][str(U)] == later[control]["books"][str(U)]
        assert early[control]["reply"][str(T)] != later[control]["reply"][str(T)]


def check():
    data = {name: load(name) for name in HASHES}
    s = run_path(str(HERE / "timing.py"))
    chart, cal, unit, _, _ = s["calibration"]()
    optical = L["load"]()
    for sense in ("1", "-1"):
        anchor = optical["6/" + sense]
        for rows in data.values():
            assert rows[sense]["source"] == anchor["source"]
            assert rows[sense]["original"] == anchor["original"]
        turn_tests(data["far"][sense], data["phases"][sense])
        for name, budget in (("pages", 27), ("second", 30)):
            compare_pages(data[name][sense], budget, s, chart, cal, unit)
    print("U separates zero through five added returns and vacancy. The first pair needs the page.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Run with assertions enabled and no arguments.")
    check()
