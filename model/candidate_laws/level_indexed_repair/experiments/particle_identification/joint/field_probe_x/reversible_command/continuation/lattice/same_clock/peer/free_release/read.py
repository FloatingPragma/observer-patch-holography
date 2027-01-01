"""W reads an unknown opening and forecasts its next receipt on a free release."""

from collections import Counter, defaultdict
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parent / "probe.py"))
R = Q["R"]
N, W, P, Z = CREW = R["LAB"]["CREW"]
ALL = tuple(product(range(3), repeat=4))
STABLE = tuple(sorted(R["S"]["reachable"]()))
NINE = Q["CUTS"]
BASE = (2, 0, 2, 2)


@cache
def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "c2c18b679432a93c77c32a531cfa94b1e4772f07f8589edec50eaf5e985f5e78"
    )
    data = json.loads(raw)
    chart = {int(u): sides for u, sides in data["chart"].items()}
    assert chart[W] == [[N, 32670726, 32676864], [32670726, 32676864, N]]
    return chart, data["runs"]


def settle(s, exterior, switch=False):
    """Independent local replay using only the deposited chart and proposed opening."""
    chart, _ = archive()
    stock = Counter(
        dict(zip(CREW, (18, 2, 3, 3) if switch else (2, 18, 3, 3), strict=True))
    )
    hands = {u: (a + k) % 3 for u, a, k in zip(CREW, BASE, s, strict=True)}
    books = defaultdict(bytearray)
    known = Counter()
    marks = []
    idle = 0
    lane = 0
    while idle < 2:
        pending = defaultdict(list)
        moved = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                d = hands.get(u, exterior)
                books[u].append(d)
                hands[u] = (d + 1) % 3
                v = chart[u][0][d]
                stock[u] -= 1
                moved = True
                if v < 0:
                    stock[v] += 1
                else:
                    assert u in chart[v][1] and v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for slot in sorted(slots):
                u = chart[v][1][slot]
                books[v].append(3 + slot)
                stock[v] += 1
                known[v] = max(known[v], known[u])
                if v == N:
                    known[N] += 1
                if v == W:
                    marks.append(known[W])
        idle = 0 if moved else idle + 1
        lane = 1 - lane
    assert sum(stock.values()) == 26
    return {str(u): word.hex() for u, word in books.items()}, marks, stock[-1]


def local(words, marks, n_slot=5):
    """One letter per W entry. Ignore accompanying marks on exterior receipts."""
    offered = iter(marks)
    for op in words:
        if op < 3:
            yield op, None
        else:
            stamp = next(offered)
            yield op, stamp if op == n_slot else None


def window(stream, size, receipts=False):
    out = []
    for letter in stream:
        out.append(letter)
        size -= int(not receipts or letter[0] >= 3)
        if size == 0:
            return tuple(out)
    raise ValueError("W has not reached the required reading.")


@cache
def possibilities():
    # Predict from the four initial doors and the exterior convention.
    # The recorded test words play no role in this enumeration.
    out = {}
    for s, h in product(ALL, range(3)):
        books, marks, _ = settle(s, h)
        out[s, h] = tuple(local(bytes.fromhex(books[str(W)]), marks))
    return out


@cache
def table(h_one, receipts):
    depth = (5 if h_one else 10) if receipts else (17 if h_one else 34)
    states = NINE if h_one else ALL
    keys = {
        window(stream, depth, receipts): case
        for case, stream in possibilities().items()
        if case[0] in states
    }
    assert len(keys) == 3 * len(states)
    return depth, keys


def decode(words, marks, n_slot=5, h_one=False, *, receipts=False):
    """Return four initial offsets. Set receipts=True for W’s own credit cut."""
    depth, keys = table(h_one, receipts)
    answer, _ = keys[window(local(words, marks, n_slot), depth, receipts)]
    return answer


def forecast(words, marks, h_one=False):
    """Predict the contact and entry gap to the next receipt from W's past."""
    depth, keys = table(h_one, True)
    past = window(local(words, marks), depth, True)
    state = keys[past]
    remainder = possibilities()[state][len(past) :]
    return next((i, op) for i, (op, _) in enumerate(remainder, 1) if op >= 3)


def depths(states, exteriors):
    runs = {
        case: word
        for case, word in possibilities().items()
        if case[0] in states and case[1] in exteriors
    }

    def minimum(receipts):
        for n in range(1, 35):
            options = defaultdict(set)
            for (s, _), word in runs.items():
                options[window(word, n, receipts)].add(R["reading"](s))
            if all(len(v) == 1 for v in options.values()):
                return n
        raise AssertionError("No unambiguous prefix")

    return minimum(False), minimum(True)


def check():
    chart, runs = archive()
    assert len(NINE) == 9 and len(STABLE) == 54 and len(ALL) == 81
    assert set(runs) == {"0", "1", "2", "switch"}
    switch = {}
    forecasts = Counter()
    for label, rows in runs.items():
        assert len(rows) == 81
        changed = label == "switch"
        for s in ALL:
            key = "".join(map(str, s))
            books, marks, sink = rows[key]
            assert settle(s, 0 if changed else int(label), changed) == (
                books,
                marks,
                sink,
            )
            words = bytes.fromhex(books[str(W)])
            assert sum(op >= 3 for op in words) == len(marks)
            if changed:
                switch[s] = tuple(local(words, marks))
                continue
            for h_one in [False, True] if s in NINE else [False]:
                for receipts in (False, True):
                    assert decode(words, marks, h_one=h_one, receipts=receipts) == s
                cut = 5 if h_one else 10
                idx = [j for j, op in enumerate(words) if op >= 3]
                prior = idx[cut - 1] + 1
                gap, op = forecast(words[:prior], marks[:cut], h_one)
                assert (gap, op) == (idx[cut] - idx[cut - 1], words[idx[cut]])
                forecasts[h_one, chart[W][1][op - 3]] += 1
    assert [len({switch[s] for s in states}) for states in (NINE, STABLE, ALL)] == [
        7,
        48,
        70,
    ]
    for name, pair, mark in (("0002", (2, 0), 6), ("0020", (2, 1), 8)):
        s = tuple(map(int, name))
        assert R["reading"](s) == pair and s in NINE
        books, marks, _ = runs["2"][name]
        assert bytes.fromhex(books[str(W)])[:13] == bytes(
            (5, 0, 1, 2, 5, 0, 1, 2, 3, 0, 1, 2, 4)
        )
        assert marks[:5] == [0, 3, 3, 3, mark]
    assert switch[0, 0, 2, 0] == switch[2, 0, 2, 0]
    assert R["reading"]((0, 0, 2, 0)) != R["reading"]((2, 0, 2, 0))
    assert all(depths(NINE, hs) == (17, 5) for hs in [(0,), (1,), (2,), range(3)])
    for states in (STABLE, ALL):
        assert [depths(states, hs) for hs in [(0,), (1,), (2,), range(3)]] == [
            (26, 8),
            (34, 10),
            (29, 8),
            (34, 10),
        ]
    assert forecasts == {
        (False, N): 152,
        (False, 32670726): 18,
        (False, 32676864): 73,
        (True, N): 5,
        (True, 32670726): 14,
        (True, 32676864): 8,
    }
    return forecasts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Next payment by H=1 restriction and sender", check())
