"""Join the two tracks by matching receipts. No door forecast or service clock."""

from collections import Counter, defaultdict, deque
from functools import lru_cache


def tracks(near, sample):
    """Stop at a pair instead of assigning the two incoming units to exits."""
    reverse = sample["reverse"]
    before = dict(zip(sorted(near), sample["clocks"], strict=True))
    heads = Counter(sample["pair"])
    incoming, outgoing = defaultdict(list), defaultdict(list)
    joint = {}
    for key, raw in sample["flow"].items():
        v = int(key)
        sources = sorted((w for w in near[v] if w != -1), reverse=reverse)
        n = 0
        prior = False
        for code in bytes.fromhex(raw):
            k = code & 7
            if k < 3:
                outgoing[v].append(near[v][k])
                prior = False
            else:
                u = sources[k - 3]
                slot = heads[v] + n
                n += 1
                incoming[u, v].append((v, slot))
                if prior:
                    assert (v, slot - 1) not in joint
                    joint[v, slot - 1] = joint[v, slot] = v, slot - 1, before[v] + n
                prior = True
        assert heads[v] + n == len(outgoing[v])

    seen = Counter()
    arcs = {}
    for u, dests in outgoing.items():
        for j, v in enumerate(dests):
            if v < 0:
                arcs[u, j] = None
                continue
            arcs[u, j] = incoming[u, v][seen[u, v]]
            seen[u, v] += 1
    assert {uv: len(slots) for uv, slots in incoming.items()} == seen

    def arm(node):
        path = [node[0]]
        while True:
            node = arcs.pop(node)
            if node is None:
                return path, None
            path.append(node[0])
            if node in joint:
                return path, joint[node]

    start = [(u, i) for u, count in heads.items() for i in range(count)]
    segments = []
    while True:
        a, b = [arm(node) for node in start]
        assert a[1] == b[1]
        left, right = a[0], b[0]
        if a[1] is None:
            break
        v, index, credit = a[1]
        assert len(left) == len(right) and left[-2] != right[-2]
        detail = (v, credit, len(left) - 1, tuple(sorted((left[-2], right[-2]))))
        segments.append((detail, left, right))
        start = [(v, index), (v, index + 1)]
    assert not arcs and len(joint) == len(segments) * 2
    return segments


def ranges(near):
    @lru_cache(maxsize=1024)
    def distances(u):
        d = {u: 0}
        queue = deque([u])
        while queue:
            v = queue.popleft()
            for w in near[v]:
                if w >= 0 and w not in d:
                    queue.append(w)
                    d[w] = d[v] + 1
        return d

    def span(left, right):
        return max(distances(u)[v] for u, v in zip(left, right, strict=True))
    return span
