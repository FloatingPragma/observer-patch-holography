"""Close the loop through 44, 67 and 42. Test the remaining freedom on every book."""

from collections import defaultdict, deque
from gzip import decompress
import json
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "anchor.py"))
PATH = (27, 44, 67, 42, 25)


def network():
    M = A["R"]["M"]
    row = json.loads(decompress((HERE / "source.json.gz").read_bytes()))[M["B"]]
    roster = {int(k): v for k, v in row["roster"].items()}
    words = {
        int(k): M["answer"](int(k), bytes.fromhex(w), roster)
        for k, w in row["collar"]["words"].items()
    }
    events = defaultdict(list)
    for h, word in words.items():
        for i, (inc, u) in enumerate(word):
            events[h, u, inc].append(i)
    links = {}
    for (h, u, inc), send in list(events.items()):
        if inc or u == row["sink"]:
            continue
        links[h, u] = list(zip(send, events[u, h, 1], strict=True))
    assert (
        sum(len(w) for w in words.values())
        == 2 * sum(map(len, links.values())) + row["collar"]["loss"]
    )
    return words, links


def derive(words, links, rows, nested):
    edges = defaultdict(list)

    def fix(u, v, d):
        edges[u].append((v, d))
        edges[v].append((u, -d))

    for h, word in words.items():
        for i in range(len(word) - 1):
            edges[h, i].append(((h, i + 1), 4))
    for (h, u), pairs in links.items():
        for i, j in pairs:
            fix((h, i), (u, j), 4)
    for h, i, j, k, t, _ in rows.values():
        fix((27, h), (27, i), 4 * (i - h))
        fix((12, k), (12, t), 4 * (t - k))
    for m, (launch, first, last, reply, _) in nested.items():
        j = rows[m][2]
        fix((12, j), (12, launch), 4 * (launch - j))
        fix((25, last), (25, reply), 12 if first == last else 4)
    # Longest paths from an auxiliary source. No physical origin enters.
    bound = 12 * sum(map(len, words.values()))
    dates = defaultdict(int)
    todo = deque(edges)
    pending = set(todo)
    while todo:
        u = todo.popleft()
        pending.remove(u)
        for v, d in edges[u]:
            if dates[v] < dates[u] + d:
                dates[v] = dates[u] + d
                assert dates[v] <= bound
                if v not in pending:
                    todo.append(v)
                    pending.add(v)
    assert all(dates[v] >= dates[u] + d for u, arcs in edges.items() for v, d in arcs)
    return dates


def local_sum(d, links, path, left, right):
    # Only differences at the same station. The first payment on each
    # directed contact is enough. It need not be a relay of the prior one.
    total = 0
    for h, u in zip(path, path[1:]):
        send, recv = links[h, u][0]
        total += d[h, send] - d[h, left]
        left = recv
    return total + d[path[-1], right] - d[path[-1], left]


def outside(d, links, launch, reply):
    f = local_sum(d, links, PATH, launch, reply)
    b = local_sum(d, links, PATH[::-1], reply, launch)
    return Q(f - b, 2)


def contrast(exterior, links):
    """All relative Y orders with like signs on X and Z, no local dates at Y."""
    limits = []
    for incoming in (False, True):

        def pairs(peer):
            if incoming:
                return [(j, i) for i, j in links[peer, 12]]
            return links[12, peer]

        lower, upper = [], []
        for yx, x in pairs(27):
            for yz, z in pairs(25):
                delta = outside(exterior, links, x, z)
                if incoming:
                    # Y receives Z after X precisely for e > -delta.
                    (lower if yx < yz else upper).append(-delta)
                else:
                    # Y sends to Z before X precisely for e > delta.
                    (lower if yz < yx else upper).append(delta)
        limits.append((max(lower), min(upper)))
    return tuple(limits)


def check():
    books, _, rows, terms, nested = A["read"]()
    words, links = network()
    print(
        len(words),
        "books",
        sum(map(len, words.values())),
        "entries",
        sum(map(len, links.values())),
        "payments",
    )
    assert (
        len(words),
        sum(map(len, words.values())),
        sum(map(len, links.values())),
    ) == (241, 9639, 4817)
    original = derive(words, links, rows, nested)
    origin_free = {(h, p): t + 100 * h for (h, p), t in original.items() if h != 12}
    # Necessity uses only the outside dates, ordered transfers and reciprocity.
    assert contrast(origin_free, links) == ((-4, 28), (-24, 4))
    # Sufficiency throughout the open interval follows by affine interpolation.
    # At the endpoints all weak inequalities hold, at zero they are strict.
    for shift in (-4, 0, 1, 4):
        endpoint = abs(shift) == 4
        d = original.copy()
        for i, (inc, u) in enumerate(words[12]):
            if u == 25:
                d[12, i] += shift if inc else -shift
        least = min(
            d[h, i + 1] - d[h, i] for h, w in words.items() for i in range(len(w) - 1)
        )
        assert least == 0 if endpoint else least > 0
        for (h, u), pairs in links.items():
            cost = 4 + shift * ({h, u} == {12, 25})
            assert cost >= 0 if endpoint else cost > 0
            assert all(d[u, j] - d[h, i] == cost for i, j in pairs)
        for h, i, j, k, t, _ in rows.values():
            assert d[27, i] - d[27, h] == 4 * (i - h)
            assert d[12, t] - d[12, k] == 4 * (t - k) - shift * (books[1][k][1] == 25)
        # Change each exterior time origin and withhold Y's dates.
        exterior = {(h, p): t + 100 * h for (h, p), t in d.items() if h != 12}
        assert exterior == origin_free
        for m, (launch, first, last, reply, back) in nested.items():
            _, i, j, _, send_x, _ = rows[m]
            assert d[12, launch] - d[12, j] == 4 * (launch - j) - shift
            assert d[25, reply] - d[25, last] == (12 if first == last else 4)
            value = outside(exterior, links, i, reply)
            assert d[12, back] - d[12, j] == value + shift
            if m in (11, 17):
                # The issue gap at Y plus the difference of reception dates
                # at Z and X measured via the route around Y.
                u = dict(links[12, 27])[send_x]
                v = dict(links[12, 25])[launch]
                gap = d[12, send_x] - d[12, launch]
                assert gap == 4 + shift
                assert outside(exterior, links, u, v) + gap == shift
        x, y, z = [
            {c: d[u, i] for i, (c, p) in enumerate(book) if p > 0}
            for u, book in zip((27, 12, 25), books, strict=True)
        ]
        sy, sz, c, pred, res = A["estimate"](x, y[184], y[186], y[200], z, terms)
        assert sy == sz == 1 and c == 16 - shift and res == (0, 0, 0)
        assert y[202] - y[200] == y[186] - y[184] == 28 + shift
        for m in terms:
            _, _, j, k, _, _ = rows[m]
            assert pred[m] == y[books[1][k][0]] - y[books[1][j][0]]
        assert list(pred.values()) == [t + shift for t in (28, 24, 24, 36, 32, 32)]
        if not endpoint:
            print(
                shift,
                "inbound difference, six Y intervals",
                list(map(int, pred.values())),
            )
    print("Exact open interval (-4, 4) for the synthetic exterior comparison.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
