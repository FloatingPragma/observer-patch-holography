"""Audit disjoint return comparisons without a simulator clock."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "rate_context.py"))
R, PRIOR, add, graph, span, D, H, I, T, U = (
    C[k] for k in ("R", "W", "add", "graph", "span", "D", "H", "I", "T", "U")
)
J, A = R["J"], R["A"]
L, V, W, EDGE, BRANCH = 33360919, 33360916, 33360912, 33364017, 32670742
PAIRS = ((D, H, 3), (L, V, 3), (L, W, 3), (L, W, 6))
HASHES = {
    "network": "0139f68afa4f95fd1d91387b6b100f72c71a1efa79a7ea1ee40058ce0f495c78",
    "reversed": "86d6415e946f33b4b1411661e968106adfca8a6ce3e79927278e734b8afb1e3a",
    "open": "8dc36aa55be1f7092ed58913044180b9aed555f6f38b67201f1c8c309e961317",
    "pilot": "f028146e245894d13e0b2cff4487f3cc8273b429bf701a11d073ccfeafe8e5b8",
    "guard": "9e82aa594fe6fd53617593d81a282151418a155a4c6edc22530944dbdf26db4d",
    "pulses": "2c549851b6978c8d0ee457b776d1654f9bac561d04ca49761b14fdbc13552bc1",
    "exit": "d524f6b241f41a0ad3b40da0455d324224124e8121ecea22d0c548f881456383",
    "holdout": "aa13e6c04d90eecea9544a4f5d5df0ffa92005d55b7c9b599be86c4b8bbb7458",
}


def load(name):
    raw = gzip.decompress((HERE / f"dual_{name}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == HASHES[name]
    return json.loads(raw)


def train():
    training = R["load"]("rate")["training"]
    chart, homes, _, _ = R["train"](training)
    past, extra = PRIOR["archive"](), load("pulses")
    for data in (past, extra):
        for k, pair in data["chart"].items():
            assert chart.setdefault(int(k), pair) == pair
    old, unit, tail = C["train"](chart, homes, training)
    left = {L}
    for _ in range(3):
        left |= {v for u in left for v in chart[u][0] if v != -1}
    area = homes | left
    assert len(area) == 26 and set(extra["pulses"]) == set(map(str, range(800, 808)))
    panels, chosen = [], {}
    for data, seeds in ((training, range(700, 708)), (past, range(194, 212)), (extra, range(800, 808))):
        for seed in seeds:
            raw = chosen[str(seed)] = data["pulses"][str(seed)]
            panels.append(list(C["passages"](chart, area, raw)))
    new = A["Calibration"](*panels, select=PRIOR["thin"])
    reverse = reverse_calibration(chart, area, homes, chosen)
    return chart, homes, area, old, new, unit, tail, reverse


def reversed_books(chosen, name):
    data = load(name)
    chosen = chosen.copy()
    assert set(chosen) == set(data["changed"])
    for k, word in data["changed"].items():
        if word is not None:
            chosen[k] = chosen[k] | {str(I): word}
    encoded = json.dumps(chosen, sort_keys=True, separators=(",", ":")).encode()
    assert sha256(encoded).hexdigest() == data["digest"]
    return chosen


def reverse_calibration(chart, area, homes, chosen):
    chosen = reversed_books(chosen, "reversed")
    reverse = chart | {I: [chart[I][0], chart[I][1][::-1]]}
    panels = [list(C["passages"](reverse, area, raw)) for raw in chosen.values()]
    cal = A["Calibration"](*panels, select=PRIOR["thin"])
    g = graph(C["passages"](reverse, homes, chosen["700"]))
    unit = span(g, (D, H, 8), (D, H, 9))
    assert unit
    return reverse, cal, unit


def previous_doors(chart, raw, payer, receiver):
    last, phases = None, []
    code = 3 + chart[receiver][1].index(payer)
    for op in bytes.fromhex(raw[str(receiver)]):
        if op < 3:
            last = op
        elif op == code:
            phases.append(last)
    return phases


def three_gaps(part, swap, standards):
    """The two spans, unlike individual returns, cancel a door-dependent offset."""
    chart, _, area, _, ordinary, unit, _, reverse = standards
    cal = ordinary
    if swap:
        chart, cal, unit = reverse
    groups = C["intakes"](chart, part)
    g = graph(C["passages"](chart, area, part))
    for payer, receiver, previous in ((D, U, 0), (L, W, 1)):
        a, b = (payer, receiver, 4), (payer, receiver, 7)
        assert groups[a] == groups[b] == ((payer,), 0)
        doors = previous_doors(chart, part, payer, receiver)
        assert doors[3] == doors[6] == previous
        row = span(g, a, b)
        assert row
        if swap:
            assert not ordinary.implies(add(row.copy(), standards[5], -3))
        assert cal.implies(add(row, unit, -3))
    for p, u, mark in PAIRS:
        assert previous_doors(chart, part, p, u)[mark-1:mark+1] == [0, 1]


def gap(adj, payer, receiver, mark, cal, unit):
    row = span(adj, (payer, receiver, mark), (payer, receiver, mark+1))
    if row is None:
        return "."
    return "+" if cal.implies(add(row, unit, -1)) else "?"


def contact(chart, books, payer, receiver, mark, cal, unit):
    """Only these two signed words enter, even for the common receiver's neighbours."""
    local = {str(u): books[str(u)] for u in (payer, receiver)}
    adj = graph(C["passages"](chart, {payer, receiver}, local))
    return gap(adj, payer, receiver, mark, cal, unit)


def wait(panel, cal, unit, tail, n):
    """Check a span using the given path, then allow one visible circuit."""
    row = span(graph(panel), (T, U, 1), (D, U, 12))
    assert row is not None
    diff = add(add(row, tail, -1), unit, -n)
    if cal.implies(diff):
        return 0
    for loop in A["T"]["circuits"](panel):
        if any(cal.implies(add(diff.copy(), loop, s)) for s in (-1, 1)):
            return 1
    raise AssertionError("no certificate for the reply interval")


def guarded(raw, standards, n):
    chart, homes, area, old, new, unit, tail, _ = standards
    assert str(T) not in raw
    selected = ((D, H), (D, U), (L, W), (L, V))
    for sites, cal, expected in ((homes, old, "++??"), (area, new, "+++?")):
        panel = list(C["passages"](chart, sites, raw))
        g = graph(panel)
        assert "".join(gap(g, p, u, 4, cal, unit) for p, u in selected) == expected
        diff = span(g, (T, U, 1), (D, U, 12))
        assert diff and cal.implies(add(add(diff, tail, -1), unit, -n)) == (n == 0)
    # Changing the registration of L only when V also hears 33360923
    # changes the second endpoint. This proves ambiguity even with all paths.
    groups = C["intakes"](chart, {str(V): raw[str(V)]})
    assert groups[L, V, 4] == ((L,), 0)
    assert groups[L, V, 5] == ((33360923, L), 1)
    blind = {k: v for k, v in raw.items() if int(k) != I}
    g = graph(C["passages"](chart, area, blind))
    for p, u in ((D, U), (D, H), (L, W), (L, V)):
        assert span(g, (p, u, 4), (p, u, 5)) is None
    del blind[str(L)]
    assert wait(list(C["passages"](chart, area, blind)), new, unit, tail, n) == (n > 0)


def clearance():
    sites = {L}
    for _ in range(12):
        sites |= {v for u in sites for v in J["adj"](u)}
    return sites


CLEARED = clearance()


def payments(raw, row, stored, case, stage):
    d, l, turns, mode, flip, swap = case
    current = {k: pair[2:] for k, pair in stored.items()}
    for k, pair in current.items():
        u = int(k)
        if k in row["opening"]:
            before = list(row["opening"][k])
            if u == EDGE or (stage == "holdout" and u == BRANCH):
                assert before[0] == 1
                before[0] = 0
            assert pair == before
        elif u in CLEARED or (stage == "exit" and u == 32670828):
            assert pair[0] == 0
    assert current[str(L)] == [0, 0] and current[str(D)] == [1, 0]
    current[str(L)] = [l, 0]
    books = R["payments"](current, turns, mode, d, raw)
    chart = {int(k): pair[:2] for k, pair in stored.items()}
    for u, rev in ((T, flip), (I, swap)):
        if rev:
            chart[u] = [chart[u][0], chart[u][1][::-1]]
    A["C"]["tickets"](chart, raw)
    exits = Counter()
    contact_words = {}
    for u, tape in books.items():
        out, inc = chart[u]
        word = []
        for op in tape:
            if op < 3 and out[op] == -1:
                exits[u] += 1
            word.append((op < 3, out[op] if op < 3 else inc[op-3]))
        contact_words[u] = word
    return exits, contact_words

def menu(stage):
    if stage == "holdout":
        return [(d, l) for d in (0, 24, 27) for l in (0, 22, 26) if d or l]
    if stage == "exit":
        return list(product((26, 29), (23, 27)))
    return list(product((25, 28), repeat=2))


def observe(raw, case, value, stage):
    d, l, turns, mode, flip, swap = case
    books = J["L"]["decode"](raw)
    count = 8 if stage in ("open", "pilot", "guard") else 7
    for p, power in ((D, d), (L, l)):
        if power:
            assert power + int(p == D) > 3*count
            issues = bytes(x for x in books[p] if x < 3)
            assert issues.startswith(bytes(range(3))*count)
    if d and l:
        order = sorted(J["adj"](I), reverse=not swap)
        pair = [p for p in order if p in (D, L)]
        heard = [order[x-3] for x in books[I] if x >= 3]
        assert [p for p in heard if p in pair][:2*count] == pair*count
        assert pair == ([L, D] if swap else [D, L])
    if not d:
        assert 5 not in books.get(U, b"")
        return None
    t, u = books[T], books[U]
    guess = J["compare"](t, u, flip)
    m = u[:u.index(5)].count(4)
    stopped = stage == "holdout" and mode == "plain" and turns == 2
    if stopped:
        assert books[BRANCH] == bytes([4])
        assert books[32670739] == bytes([3, 0, 4, 1])
        # The junction can later hear from 32670725 on the far side.
        assert books[32670748] in (bytes([4, 2]), bytes([4, 2, 5, 0]))
    elif stage == "exit" and mode == "plain":
        # X can receive and pay once more after its two launch issues.
        x = J["F"]["X"]
        assert books[x] in (bytes([4, 5, 2, 0]), bytes([4, 5, 2, 0, 5, 1]))
        path, _ = J["incoming"](books | {x: books[x][:4]})
        assert len(path) == 11+2*value
    assert guess == (-1 if stopped else value)
    assert m == ((8, 8, 9, 10, 11, 11)[guess] if guess >= 0 else 11)
    return 11-m


def panel_keys(stage):
    return ("1/1",) if stage == "pilot" else ("0/0", "0/1", "1/0", "1/1")


def check_stage(stage, previous, standards):
    chart, _, area, _, cal, unit, tail, _ = standards
    data = load(stage)
    totals, results = Counter(), Counter()
    seen, pairs_seen = set(), set()
    for sense in (("1",) if stage == "pilot" else ("1", "-1")):
        small, wide = (data[f"{size}/{sense}"] for size in (9, 10))
        original = previous[sense]
        for experiment in (small, wide):
            for name in ("source", "original"):
                assert experiment[name] == original[name]
            assert set(experiment["trials"]) == set(panel_keys(stage))
        for key in panel_keys(stage):
            a, b = map(int, key.split("/"))
            ref = original["panels"][key]
            rows = []
            for experiment in (small, wide):
                row = experiment["trials"][key]
                assert row["setup"] == ref["setup"] and row["adjust"] == ref["turns"]["4"]
                assert row["opening"] == R["jobs"](ref, 4)
                assert len(row["books"]) == len(menu(stage))*(1 if stage == "pilot" else 24)
                rows.append(row)
            for power, turns, mode, flip, swap in product(menu(stage), range(3), ("plain", "vacant"), range(2), range(2)):
                case = (*power, turns, mode, flip, swap)
                if stage == "pilot" and case[2:] != (2, "plain", 0, 0):
                    continue
                tag = "/".join(map(str, case))
                value = -1 if mode == "vacant" else a+b+(0, 1, 3)[turns]
                words = []
                for width, lab, row in zip((9, 10), (small, wide), rows, strict=True):
                    run = row["books"][tag]
                    raw, loss = run["books"], run["loss"]
                    n = observe(raw, case, value, stage)
                    totals[width, loss] += 1
                    if lab["chart"] is None:
                        assert len(run["digest"]) == 64
                        continue
                    stored = lab["chart"][key]
                    assert all(pair[:2] == chart[int(k)] for k, pair in stored.items() if int(k) in area)
                    lost, contacts = payments(raw, row, stored, case, stage)
                    assert lost.total() == loss
                    if loss:
                        assert stage == "guard" and width == 9 and lost == {32670828: 1}
                    words.append(contacts)
                    d, l = power
                    pair_key = (power, tuple(raw.get(str(p)) for p in (H, W, V, D, L)))
                    if pair_key not in pairs_seen:
                        for p, u, j in PAIRS:
                            if (p == D and d) or (p == L and l):
                                assert contact(chart, raw, p, u, j, cal, unit) == "+"
                        pairs_seen.add(pair_key)
                    if stage == "holdout" or (stage == "guard" and swap):
                        continue
                    part = {k: v for k, v in raw.items() if int(k) in area and int(k) != T}
                    stamp = swap, n, tuple(sorted(part.items()))
                    if stamp in seen:
                        continue
                    seen.add(stamp)
                    if stage == "guard":
                        guarded(part, standards, n)
                    else:
                        three_gaps(part, swap, standards)
                        blind = {k: v for k, v in part.items() if int(k) not in (I, L)}
                        wait(list(C["passages"](chart, area, blind)), cal, unit, tail, n)
                if words:
                    results[words[0] == words[1]] += 1
    if stage == "open":
        assert totals.total() == 1536
        for width, low, high in ((9, 8, 16), (10, 7, 15)):
            losses = [n for size, n in totals if size == width]
            assert min(losses) == low and max(losses) == high
    elif stage == "pilot":
        assert totals == {(9, 1): 4, (10, 1): 4}
    elif stage == "guard":
        assert totals == {(9, 1): 40, (9, 0): 728, (10, 0): 768}
        assert results == {True: 728, False: 40}
    else:
        count = 1536 if stage == "holdout" else 768
        assert totals == {(9, 0): count, (10, 0): count}
        assert results == {True: count}
    print(stage, totals.total()//2, "settings at both widths")


def check():
    standards = train()
    previous = R["load"]("divert")
    for stage in ("open", "pilot", "guard", "holdout", "exit"):
        check_stage(stage, previous, standards)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
