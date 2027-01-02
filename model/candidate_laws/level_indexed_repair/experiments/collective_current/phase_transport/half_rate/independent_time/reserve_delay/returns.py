"""Identify the order of the two returns at A from W and X alone."""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "passive.py"))
A, D, C, Q, X, Y, W = 1937, 2032, 2039, 1993, 1576, 1583, 1942
S = 1941
STATIONS = A, D, C, Q, X, Y, W, S
ORDERS = tuple(permutations((X, D, W)))
DIGEST = "5402754c9932ed2a97360e93261bf0e13aa6dc57f44260d2c97d9eb986a95b97"


@cache
def layout(level, order):
    chart, at = LAB["layout"](level, False)
    if level == 202:
        assert tuple(at[u] for u in STATIONS) == (65173, 65178, 65183, 65163, 65266, 65271, 65174, 65171)
    names = {at[u]: u for u in STATIONS}
    contacts = {u: [tuple(names.get(v, -v - 1) for v in group)
                    for group in chart[at[u]]] for u in STATIONS}
    assert set(contacts[D][1]) == {A, C, Q} and set(contacts[A][1]) == set(order)
    contacts[D][1] = (A, C, Q)
    contacts[A][1] = order
    return at, contacts


def decode(raw, level, order, gate=False):
    at, contacts = layout(level, order)
    observed = STATIONS if gate else STATIONS[:-1]
    assert set(map(int, raw)) == {at[u] for u in observed}
    books = {u: bytes.fromhex(raw[str(at[u])]) for u in observed}
    events = {}
    for u, book in books.items():
        assert len(book) == 32
        events[u] = []
        intake = 0
        receiving = False
        for b in book:
            code = b % 8
            assert code < 6
            inc = code >= 3
            if inc and not receiving:
                intake += 1
            receiving = inc
            peer = contacts[u][inc][code % 3]
            events[u].append((inc, peer, intake, b // 8))
    return books, events


def senders(events, i):
    # Observing the first issue closes intake i, without a timeout.
    assert any(not incoming and j == i for incoming, _, j, _ in events)
    return tuple(v for incoming, v, j, _ in events if incoming and j == i)


def event(events, incoming, peer, ordinal):
    for k, (inc, v, _, _) in enumerate(events):
        if (inc, v) == (incoming, peer):
            ordinal -= 1
            if not ordinal:
                return k
    raise AssertionError("Missing registered payment")


def witnesses(w, x):
    return A in senders(w, 2), A not in senders(x, 3)


def receiver(a):
    d = event(a, True, D, 1)
    x = event(a, True, X, 2)
    return a[d][2], a[x][2], d, x


def payment(events, u, v, ordinal):
    issue = event(events[u], False, v, ordinal)
    receipt = event(events[v], True, u, ordinal)
    assert events[u][issue][3] == events[v][receipt][3]
    return issue, receipt


def audit(books, events, predicted, gate, order):
    """Match the two routes and check whether W could have decided the race."""
    ad, da_in = payment(events, A, D, 1)
    ax, xa_in = payment(events, A, X, 1)
    da, d = payment(events, D, A, 1)
    xy, yx_in = payment(events, X, Y, 1)
    yx, xy_in = payment(events, Y, X, 1)
    xa, x = payment(events, X, A, 2)
    aw, wa_in = payment(events, A, W, 1)
    wa, w = payment(events, W, A, 2)
    assert (ad, ax) == (2, 3) and da_in < da and xa_in < xy < xy_in < xa and yx_in < yx
    assert min(d, x, w) == 4 and min(d, x) < aw
    if gate or predicted == 0:
        assert min(d, x) == 4
    elif predicted == 1:
        assert (w == 4) == (order[0] == W)
    assert (wa_in < wa) == (gate or predicted == 0)
    if predicted == 0:
        assert d < aw < x and wa_in < wa
    elif predicted == 2:
        again, held = payment(events, A, D, 2)
        assert max(w, x) < again < d and held < da
        assert events[A][again][2] - events[A][aw][2] == int(gate)
        if gate:
            assert senders(events[A], 3) == (W,)
    else:
        assert max(d, x) < aw
        assert (x < d) == (order.index(X) < order.index(D))
    if gate:
        assert senders(events[W], 2).count(A) == 1
        assert min(d, x) < aw and wa_in < wa and aw < w
    return books[A][:ax + 1], books[D][:da + 1], books[X][:xa + 1], books[Y][:yx + 1]


def count_pair(w, x):
    """Use only the two local books. Neither the setting nor A's book enters."""
    return w[event(w, True, A, 1)][2], x[event(x, True, A, 2)][2]


def closed_prefix(word, events, group):
    for k, (inc, _, i, _) in enumerate(events):
        if not inc and group == i:
            return word[:k + 1]
    raise AssertionError("Unclosed intake")


def verify(raw, gate, test=False):
    counts = Counter()
    seen = set()
    for level, scan in ((5, 0), (202, 0), (202, 1)):
        for index, order in enumerate(ORDERS):
            prefixes, single = {}, {}
            for resident, left, right in product(range(2), range(3), range(3)):
                paired = not resident and left == right and left <= 1
                if gate and paired == test:
                    continue
                key = f"{level}/{scan}/{index}/{resident}/{left}/{right}"
                seen.add(key)
                books, events = decode(raw[key], level, order, gate)
                flags = witnesses(events[W], events[X])
                w, x = count_pair(events[W], events[X])
                reading = w + x - 6
                i, j, d, pos = receiver(events[A])
                sign = (i > j) - (i < j)
                assert sign == reading
                predicted = 0 if resident else min(left, right)
                assert sign == predicted - 1
                assert (i, j) == ((2, 3), (2, 2), (3 + gate, 2))[predicted]
                assert (w, x) == ((2, 3), (3 - gate, 3 + gate), (3 - gate, 4 + gate))[predicted]
                assert flags == (w == 2, x > 3)
                payers = ({D}, {D, X}, {X})[predicted]
                if not gate and predicted != 0:
                    payers = payers | {W}
                assert senders(events[A], 2) == tuple(u for u in order if u in payers)
                issues = sum(not entry[0] for entry in events[A][min(d, pos):max(d, pos)])
                assert issues == (1, 0, 2)[predicted]
                prefix = audit(books, events, predicted, gate, order)
                if paired:
                    prefixes[left] = prefix
                if not gate and not resident and left == right:
                    single[left] = (closed_prefix(books[W], events[W], 2),
                                    closed_prefix(books[X], events[X], 3))
                counts[predicted] += 1
            if not gate:
                assert single[0][1] == single[1][1] and single[1][0] == single[2][0]
            if not test:
                assert prefixes[0] == prefixes[1]
    assert set(raw) == seen
    measured = tuple(counts[i] for i in range(3))
    expected = (234, 36, 18) if test else (18, 18, 0) if gate else (252, 54, 18)
    assert measured == expected
    print(len(seen), "releases, early, joint, late", *measured)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    for name, digest in (
        ("returns", DIGEST),
        ("gate", "993eb968d1471cc9bebfe92121da224d2d10d82f8f98912133ca2ba6943e5f6f"),
        ("test", "979f030051b6c24484255aea09a1ffcc3b53ee720b3f88e1c66d1880e6764704"),
    ):
        data = gzip.decompress((HERE / f"{name}.json.gz").read_bytes())
        assert sha256(data).hexdigest() == digest
        verify(json.loads(data), name != "returns", name == "test")
