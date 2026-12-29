"""A fixed reporting tree, its locally selected input contacts and its opening stock."""

from collections import Counter, defaultdict, deque

RECEIVER = 43
SEAL = 13
TOTAL = 12


def wiring(sites, catchers):
    parent = {RECEIVER: None}
    depth = {RECEIVER: 0}
    queue = deque([RECEIVER])
    while queue:
        h = queue.popleft()
        for v in sorted(sites[h]["near"]):
            if v in sites and v not in parent:
                parent[v] = h
                depth[v] = depth[h] + 1
                queue.append(v)
    size = Counter()
    for h in catchers:
        while h != RECEIVER:
            size[h] += 1
            h = parent[h]
    children = defaultdict(list)
    for h in sorted(size):
        children[parent[h]].append(h)
    assert sorted(children[RECEIVER]) == sorted(h for h in size if depth[h] == 1)
    slots = {
        h: {3 + sites[h]["priority"].index(v) for v in children[h]}
        for h in [*size, RECEIVER]
    }
    order = sorted(size, key=lambda h: (-depth[h], h))
    return parent, slots, size, order


def decode(receipts, n):
    candidate = receipts - SEAL * n
    return candidate - 6 if 0 <= candidate <= TOTAL else None
