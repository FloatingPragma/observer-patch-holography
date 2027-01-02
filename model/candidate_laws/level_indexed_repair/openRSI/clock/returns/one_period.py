"""The sharp timing tradeoff across opening 1486, including grant controls."""

from collections import Counter, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FRAME = run_path(str(HERE / "one_frame.py"))
PACKET = FRAME["PACKET"]
GRANT = run_path(str(HERE / "margin.py"))["changed"]
nth = FRAME["nth"]
SCALE = 5000


def panels():
    # Preserve the frozen order of each archive and the directed matches.
    import json
    from gzip import decompress
    from hashlib import sha256

    for name, digest in PACKET["ARCHIVES"].items():
        data = decompress((PACKET["EX"] / (name + ".json.gz")).read_bytes())
        assert sha256(data).hexdigest() == digest
        yield json.loads(data)
    yield GRANT()


def compare(a, b):
    reverse, shift = a[:2]
    assert a[:4] == b[:4] and a[4:6] == [113, 118] and b[4:6] == [114, 118]
    assert [g for g in a[6] if g[0] != 8] == [g for g in b[6] if g[0] != 8]
    x, y = FRAME["records"](a), FRAME["records"](b)

    def endpoints(record, u, v, j):
        words, entries = record
        left = nth(words[u], -v, j)
        right = nth(words[v], u, j)
        return entries[u][:left], entries[v][:right]

    def counts(prefix):
        return sum(v[0] > 0 for v in prefix)

    for u, v in ((38, 21), (3, 8), (8, 19)):
        for j in (1, 2):
            assert endpoints(x, u, v, j) == endpoints(y, u, v, j)

    first, second = 20 + shift, 39 + 2 * shift
    earlier = [endpoints(z, 3, 8, first) for z in (x, y)]
    later = [endpoints(z, 8, 19, second) for z in (x, y)]
    assert earlier[0][0] == earlier[1][0]
    assert [counts(r) for lft, r in later] == [second, second]
    gaps = [
        len(sig[1]) - len(response[0])
        for sig, response in zip(earlier, later, strict=True)
    ]
    assert gaps == ([2, -1] if reverse else [1, -3])
    if reverse:
        old = endpoints(x, 38, 21, first - 1)
        assert old == endpoints(y, 38, 21, first - 1)
        one, two = (endpoints(z, 38, 21, first) for z in (x, y))
        assert one[0] == two[0] and len(one[0]) == 117 + 6 * shift
        assert [counts(q) for q in (old[1], one[1], two[1])] == [
            55 + 3 * shift,
            59 + 3 * shift,
            58 + 3 * shift,
        ]


def construct(rows, mode):
    assert mode in ("prompt", "steady", "expanded")
    rich = mode != "steady"
    # Each prefix vertex has precisely one parent, except at the first
    # signed entry. The parent number is itself a lossless prefix code.
    nodes = {}
    parent = [0]
    links = set()
    targets = {}
    for row in rows:
        if rich:
            books, inputs = FRAME["records"](row)
        else:
            books = PACKET["books"](row)
        waiting = {}
        for u, word in books.items():
            prev = -u
            if rich:
                # Paid preparation at 3 or 10 is a local input there only.
                prev = -8 * u - 4 * int(row[0]) - int(u in (3, 10)) * row[2]
            paid = Counter()
            index = 0
            for h, v in enumerate(word):
                key = (prev, inputs[u][h]) if rich else (prev, v)
                curr = nodes.get(key)
                if curr is None:
                    curr = len(parent)
                    parent.append(prev)
                    nodes[key] = curr
                prev = curr
                if v > 0:
                    index += 1
                    if u in (19, 21):
                        value = SCALE * (12 * index if u == 19 else 8 * index - 6)
                        assert targets.setdefault(curr, value) == value
                if v == -42:
                    continue
                paid[v] += 1
                contact = (u, -v, paid[v]) if v < 0 else (v, u, paid[v])
                if contact in waiting:
                    other = waiting.pop(contact)
                    links.add((curr, other) if v < 0 else (other, curr))
                else:
                    waiting[contact] = curr
        assert not waiting
    print(
        mode.title(),
        len(nodes),
        "prefixes,",
        len(links),
        "matches,",
        len(targets),
        "targets",
        flush=True,
    )
    del nodes
    if mode == "expanded":
        assert (len(parent) - 1, len(links), len(targets)) == (642241, 369849, 26232)
        certify(parent, links, targets, 8 * SCALE + 5, 0)
        certify(parent, links, targets, 7, 4 * SCALE - 1)
    elif mode == "prompt":
        certify(parent, links, targets, 0, 4 * SCALE)
    else:
        certify(parent, links, targets, 8 * SCALE, 0)


def certify(parent, links, targets, limit, radius):
    # Every arc means t[end] >= t[start]+weight, in units of 1/5000.
    # Both senses of a bound are also checked directly on the result.
    n = len(parent)
    graph = [[] for _ in range(n)]
    for v, u in enumerate(parent):
        if u > 0:
            graph[u].append((v, 1))
    incoming = {}
    for u, v in links:
        graph[u].append((v, 1))
        graph[v].append((u, -1 - limit))
        # Require the same hold whenever the receiving prefix agrees.
        same = incoming.setdefault(v, u)
        if same != u:
            graph[u].append((same, 0))
            graph[same].append((u, 0))
    t = [-100 * SCALE] * n
    for v, y in targets.items():
        t[v] = y - radius
    queue = deque(targets)
    queue.extend(v for v in range(1, n) if v not in targets)
    active = bytearray([1]) * n
    while queue:
        u = queue.popleft()
        active[u] = 0
        for v, w in graph[u]:
            z = t[u] + w
            if t[v] >= z:
                continue
            assert z <= targets.get(v, 2000 * SCALE) + radius
            t[v] = z
            if not active[v]:
                if queue and t[queue[0]] < z:
                    queue.appendleft(v)
                else:
                    queue.append(v)
                active[v] = 1
    assert all(t[v] > t[u] for v, u in enumerate(parent) if u > 0)
    assert all(t[u] == t[incoming[v]] for u, v in links)
    assert min(t[v] - t[u] for u, v in links) >= 1
    assert max(t[v] - t[u] - 1 for u, v in links) == limit
    assert max(abs(t[v] - y) for v, y in targets.items()) == radius
    print("Max hold", limit, "max date error", radius, "in units of 1/5000", flush=True)


def check():
    groups = list(panels())
    assert list(map(len, groups)) == [384, 64, 256, 288, 12]
    trials = groups[3]
    for i in range(0, 288, 9):
        compare(trials[i], trials[i + 1])
    print("32 comparisons, 16 per priority", flush=True)
    rows = sum(groups, [])
    for mode in ("steady", "prompt"):
        construct(rows, mode)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
