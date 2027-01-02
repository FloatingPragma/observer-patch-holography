"""Repeated directed payments on all 43 undisturbed releases. See REPEAT_LEGS.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A, B = 5170, 4720
FOUR = {3142: 425, 4949: 448, 3697: -179, 4728: -791}


def archive(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def repeats(p, entries, links, sink, hand, initial, rev):
    turns = Counter()
    packets = {u: iter(a) for u, w, a in entries}
    signs = {u: iter(bytes.fromhex(w)) for u, w, a in entries}
    assert set(packets) == set(p) and len(entries) == len(packets)
    book = []
    for i, u in enumerate(p):
        outgoing = p[i + 1] if i + 1 < len(p) else sink
        door = (hand[u] + sum(initial[u][:3]) + turns[u]) % 3
        turns[u] += 1
        if i:
            incoming = next(packets[u])
            assert len(incoming) == 14 and incoming[:2] == [p[i - 1], 31]
            slots = sorted((w for w in links[u] if w != sink), reverse=rev)
            assert next(signs[u]) == 251 + slots.index(p[i - 1])
            book.append((u, incoming, door, outgoing))
        else:
            book.append(None)
        assert links[u][door] == outgoing and next(signs[u]) == 248 + door
    assert all(next(it, None) is None for it in (*packets.values(), *signs.values()))
    a, b = ([i for i, v in enumerate(p) if v == u] for u in (A, B))

    def leg(i, j):
        x, y = sorted((i, j))
        # Through the last receipt only. Its reissue is outside the leg.
        return book[x:y] + [book[y][:2]]

    assert leg(a[1], a[2]) == leg(a[4], a[5])
    for k in (1, 2):
        assert leg(a[k], b[2]) == leg(a[k + 3], b[5])
    return a[2] - b[2]


def freedom(paths):
    def local(p, i, j):
        b = [x for x, v in enumerate(p) if v == B]
        return Counter(tuple(p[t - 1 : t + 2]) for t in range(b[i - 1], b[j - 1]))

    p = {h: local(w, 3, 4) for h, w in paths.items()}
    q = {h: local(w, 4, 6) for h, w in paths.items()}
    private = {}
    for h, w in p.items():
        choices = set(w).difference(*(v for g, v in p.items() if g != h))
        if h != 3699:
            choices.difference_update(*q.values())
        private[h] = min(choices)
        assert w[private[h]] == 1
    assert private[3699] == (3892, 3697, 3892) and q[3699][private[3699]] == 0
    unit = (4509, B, 4505)
    assert all(p[h][unit] == 0 and q[h][unit] == 1 for h in paths)
    # Sharp contrast threshold for a common duration per signed turn.
    total = Counter()
    for h, c in FOUR.items():
        total.update({t: c * n for t, n in p[h].items()})
    assert ((+total).total(), (-total).total()) == (44327, 36627)


def radial(g, links, paths):
    c = g["C"]
    da, db = (c["distances"](links, u) for u in (A, B))
    assert max(max(da.values()), max(db.values())) == 100
    terms = ((86, 4941, 1, 5, 1, 6), (14, 5873, 4, 5, 4, 6), (13, 5632, 7, 5, 7, 6))
    eq = {3142: -409, 3697: 168, 3892: 127}
    rows = {
        h: (c["readings"](p, A, da), c["readings"](p, B, db)) for h, p in paths.items()
    }
    for side in (0, 1):
        for k in range(101):
            signed = magnitude = 0
            for h, w in FOUR.items():
                v = g["gaps"](rows, h, k)[0] if side else 0
                signed += w * v
                magnitude += abs(w) * v
            cost = 1000 * sum(
                w * g["contributions"](rows, key, k)[side] for w, *key in terms
            )
            for h, w in eq.items():
                prices = list(rows[h][side].values())
                diff = (prices[5][k] - prices[2][k]) * (1 - 2 * side)
                cost += 1000 * w * diff + abs(w * diff)
            assert 1000 * signed - 2 * magnitude >= cost
    # The full ball counts every transfer, a consistent example.
    assert all(c["window"](a, b, {100: 1}, {100: 1}) > 0 for a, b in rows.values())


def check():
    g = run_path(str(HERE / "relative_gain.py"))
    c = g["C"]
    relay = run_path(str(HERE / "relay_pair.py"))
    sink, links, hand, book = c["N"]["read"]()
    assert [sum(book[u][3:]) for u in (A, B)] == [215, 329]
    paths = {p[0]: p for p in archive("common_rates.json.gz", c["DIGEST"])}
    trials = relay["selection"](links, hand, book, sink)
    assert len(paths) == 520 and len(trials) == 43
    assert trials == {h: p for h, p in paths.items() if p.count(B) >= 6}
    data = archive("relay_pair.json.gz", relay["DIGEST"])
    assert len(data) == 2
    for rev, entries in enumerate(data):
        assert [h for h, _ in entries] == list(trials)
        counts = Counter(
            repeats(trials[h], e, links, sink, hand, book, bool(rev))
            for h, e in entries
        )
        assert counts == {-6: 33, 8: 7, 12: 3}

        def ends(row):
            return [(u, w, a) for u, w, a in row if u in (A, B)]

        ref = ends(dict(entries)[5873])
        same = {h: trials[h] for h, e in entries if ends(e) == ref}
        assert len(same) == 19 and FOUR.keys() <= same.keys()
        orders = Counter(c["N"]["order"](p) for p in same.values())
        assert orders == {c["N"]["X"]: 5, c["N"]["Y"]: 14}
        for p in same.values():
            a, b = ([i for i, v in enumerate(p) if v == u] for u in (A, B))
            if c["N"]["order"](p) == c["N"]["X"]:
                assert b[2] < a[1] < a[3] < b[3]
            else:
                assert a[2] < b[2] < b[3] < a[3]
        freedom(same)
    radial(g, links, paths)
    print("43 repeated legs at both priorities, 19 free P and Q/P, 202 radial checks")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
