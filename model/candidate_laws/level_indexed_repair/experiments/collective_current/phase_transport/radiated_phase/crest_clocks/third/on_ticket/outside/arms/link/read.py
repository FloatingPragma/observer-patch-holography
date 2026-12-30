"""Recover the two readings without the source setting, gate settings or service dates."""

from itertools import pairwise, product
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TRAIN = run_path(str(HERE.parent / "predict.py"))
LAB = TRAIN["LAB"]
F, P, R, B = (TRAIN[k] for k in ("F", "P", "R", "B"))
COMMON = (HERE.parents[8] / "particle_identification/photon/three_flights/pilot"
          / "radar/source/retained/common_clock")
GUIDE = run_path(str(COMMON / "read.py"))
MAP = GUIDE["R"]["P"]
load, positions = GUIDE["load"], MAP["positions"]
ROUTES = {"direct": (), "one": (62793,), "two": (62839, 62793)}
ENDS = (1932, 1922)


def dates(pilot, sender):
    """Only 1945's own issues to 1950 and receipts from the selected line."""
    marks = positions(pilot, "out", 1950)
    return [sum(j < i for j in marks) for i in positions(pilot, "in", sender)]


def interval(pilot, offset):
    left, right = (dates(pilot, u) for u in ENDS)
    if max(len(left), len(right)) < 2:
        return None
    stamps = [min(v[j] - d for v, d in ((left, 0), (right, offset)) if len(v) > j)
              for j in (0, 1)]
    return stamps[1] - stamps[0]


def guide(log):
    page = log[1950]
    (launch,) = positions(page, "out", 1947)
    (answer,) = positions(page, "in", 1949)
    ticks = positions(page, "in", 1945)
    assert len(ticks) == 216 and len(positions(log[1945], "out", 1950)) == 216
    return sum(launch < j < answer for j in ticks)


def source(raw, detours, originals):
    assert bytes.fromhex(raw[str(F)]) == bytes(map(int, "4501324501"))
    panel = {}
    for u in (F, P, B, R, *detours):
        panel[u] = MAP["peers"](u), MAP["inputs"](u, False), bytes.fromhex(raw[str(u)])
    route = [(F, R, 1), (R, F, 1), (F, B, 1)]
    for v in detours:
        route.extend(((B, v, 1), (v, B, 1)))
    route.extend(((B, F, 2), (F, R, 2)))

    def passages(books):
        graph = LAB["passages"](books, 63201)

        def step(a, b):
            (item,) = [t for v, t, sign in graph[a] if v == b and sign == 1]
            return item

        # The two issues from F to P and R share both batches. P takes
        # only F's receipt before issuing each report down the line.
        blocks = list(LAB["blocks"](books[F]))
        for i in (1, 2):
            assert blocks[2*i-2] == (((B, i), (P, i)), ((P, i), (R, i)))
            assert step((F, P, i), (P, 63201, i)) == ((P, (F,), (63201,)), 0, 0)
        return [step(a, b) for a, b in pairwise(route)]

    local = passages(panel)
    if not detours:
        for v in (0, 1):
            row = originals[f"52/{v}/2/three"]
            match = {u: TRAIN["decode"](row, u) for u in panel}
            assert passages(match) == local
    return len(local)


def relays(log, branches, controls):
    assert len({63201, *sum(branches, [])}) == 1 + sum(map(len, branches))
    assert {1945, P, F, B, R}.isdisjoint(sum(branches, []))
    assert len(positions(log[P], "out", 63201)) == 2

    def inspect(previous, u, count):
        page = log[u]
        triggers = positions(page, "in", previous)
        sends = [j for j, (s, _, _) in enumerate(page) if s == "out"]
        assert len(triggers) >= count and len(sends) == 3*count
        for j in range(count):
            turn = sends[3*j:3*j+3]
            assert triggers[j] < turn[0] <= turn[-1] < (triggers+[len(page)])[j+1]
            assert {page[i][1] for i in turn} == set(MAP["peers"](u))

    inspect(P, 63201, 2)
    for branch, control in zip(branches, controls, strict=True):
        count = 2
        for j, u in enumerate(branch):
            prev = branch[j-1] if j else 63201
            assert len(positions(log[u], "in", prev)) == count
            if j == len(branch)//2 and control == "cut":
                count -= 1
            inspect(prev, u, count)
        assert len(positions(log[1945], "in", branch[-1])) == count


def local_bit(u, book, prior, spill, swap=False):
    """Use one station's ink and its own registered receipt priority."""
    order = MAP["inputs"](u, False)
    if swap:
        order = order[::-1]
    incoming = [order[x-3] for x in bytes.fromhex(book) if x >= 3]
    assert incoming.count(prior) == incoming.count(spill) == 2
    return incoming.index(spill) < incoming.index(prior, incoming.index(prior)+1)


def two_readers(first, second, swap=False):
    return (local_bit(63154, first, 63159, 63165, swap),
            local_bit(62815, second, 62808, 62812, swap))


def normalize(raw, swap):
    # Preserve the sequence, translating two reversed input slot charts
    # to the ordinary one for the independent signed-contact verifier.
    if not swap:
        return raw
    raw = raw.copy()
    for u in ("63154", "62815"):
        raw[u] = bytes(8-v if v >= 3 else v for v in bytes.fromhex(raw[u])).hex()
    return raw


def check(layout):
    bend, double = layout == "bend", layout != "single"
    if bend:
        data = json.loads(lzma.decompress((HERE / "order.json.xz").read_bytes()))
    else:
        data = load(HERE / ("second.json.gz" if double else "books.json.gz"))
    branches = data["lines"] if double else [data["line"][1:]]
    sizes = {"single": [363], "double": [363, 395], "bend": [365, 395]}
    assert list(map(len, branches)) == sizes[layout]
    assert [b[-1] for b in branches] == list(ENDS[:len(branches)])
    runs = {tuple(key.split("/")): v for key, v in data["runs"].items()}
    reference = load(COMMON / "clocks.json.gz")
    originals = load(HERE.parents[1] / "books.json.gz")
    cases = {("plain",), ("late",), ("cut",), ("both",)}
    if double:
        cases = {(x, x) for x in ("plain", "late", "cut")}
        for x in ("first", "late", "both", "cut"):
            cases.update(((x, "plain"), ("plain", x)))
        pilot = GUIDE["signed"](runs["1603", "direct", "plain", "plain"], False)[0][1945]
        offset = dates(pilot, 1922)[0] - dates(pilot, 1932)[0]
        assert offset == (15 if bend else 16)
    if bend:
        cases.add(("plain", "plain", "swap"))
        left, right = branches
        assert (left[5], left[10], right[2], right[5]) == (63165, 62812, 63154, 62815)

    assert set(runs) == {(t, r, *c) for t, r, c in product(("1603", "189"), ROUTES, cases)}
    ordinary = {}
    sector = 2 if bend else 4
    for target, route in product(("1603", "189"), ROUTES):
        prompt = runs[target, route, *(["plain"]*len(branches))]
        ordinary[target, route] = GUIDE["signed"](prompt, False)[0][1945]
    for (target, route, *settings), raw in runs.items():
        swap = settings[-1] == "swap"
        if swap:
            settings.pop()
        if bend:
            bits = two_readers(raw["63154"], raw["62815"], swap)
        ordered = normalize(raw, swap)
        if swap:
            plain = runs[target, route, "plain", "plain"]
            assert ordered.keys() == plain.keys()
            assert all(ordered[u] == plain[u] for u in ordered if u not in ("63154", "62815"))
        log, _ = GUIDE["signed"](ordered, False)
        pilot = log[1945]
        if double:
            observed = interval(pilot, offset)
        assert guide(log) == (19 if bend else 23) + (target == "189")
        mask = 1 if target == "1603" else 2
        old = reference[f"{sector}/{mask}/{target}"]["shots"]["2"]
        assert all(raw[u].startswith(book) for u, book in old.items())
        relays(log, branches, settings)
        n = source(raw, ROUTES[route], originals)
        assert n % 2 == 0
        if bend:
            assert bits == tuple(n >= cut if swap else n > cut for cut in (4, 6))
            if not swap:
                assert 2 + sum(bits) == n//2
        original = ordinary[target, route]
        for branch, setting in zip(branches, settings, strict=True):
            first, last = dates(original, branch[-1])
            assert last - first == n//2
            wanted = [first + (setting in ("first", "both"))]
            if setting != "cut":
                wanted.append(last + (setting in ("late", "both")))
            assert dates(pilot, branch[-1]) == wanted
        if double:
            assert dates(original, 1922)[0] - dates(original, 1932)[0] == offset
            expected = None if settings == ["cut", "cut"] else n//2 + (settings == ["late", "late"])
            assert observed == expected

    for target in ("1603", "189"):
        for before, after in pairwise(ROUTES):
            short = runs[target, before, *(["late"]*len(branches))]
            long = runs[target, after, *(["plain"]*len(branches))]
            changed = {int(u) for u in short.keys() | long.keys() if short.get(u) != long.get(u)}
            assert changed.isdisjoint((F, 1945, 1950, 63201))
            overlap = changed.intersection(sum(branches, []))
            if bend:
                assert (63154 if before == "direct" else 62815) in overlap
            else:
                assert overlap == ({63154} if double and before == "direct" else set())
    print(len(runs), "joined trials on", layout, "guide sector", sector)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments.")
    for name in ("single", "double", "bend"):
        check(name)
