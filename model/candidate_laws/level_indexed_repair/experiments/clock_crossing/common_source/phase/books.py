"""Audit signed books. Select the signed past of a receipt without service times."""

from collections import Counter, defaultdict, deque


def doors(word):
    return [x % 8 for x in word if x % 8 < 3]


def matching(d, words, buyers, initial=None):
    """Match the two original ends by direction and ordinal, checking labels."""
    n = len(words)
    transfers = defaultdict(deque)
    spent, received = [], []
    for u, word in enumerate(words):
        sent = doors(word)
        start = (initial[u]+1) % 3 if initial is not None else sent[0]
        assert all(door == (start+k) % 3 for k, door in enumerate(sent))
        spent.append(len(sent))
        received.append(len(word)-len(sent))
        assert spent[u]-received[u] == (3 if initial is None else buyers.count(u))
        for i, x in enumerate(word):
            if x % 8 < 3:
                v = d["graph"][u][x % 8]
                if v < n:
                    transfers[u, v].append((i, x//8))
    # For each receipt store the size of the necessary prefix at its payer.
    incoming = [[] for _ in words]
    for v, word in enumerate(words):
        for j, x in enumerate(word):
            slot = x % 8
            if slot >= 3:
                assert slot < 6
                u = d["intake"][v][slot-3]
                assert 0 <= u < n
                i, payload = transfers[u, v].popleft()
                assert payload == x//8
                incoming[v].append((j, u, i+1))
    assert not any(transfers.values())
    return spent, received, incoming


def chain(d, words, source):
    """One unit. Give each receiving endpoint its matched payment in order."""
    n = len(words)
    cursors = [iter(w) for w in words]
    u = source
    while u < n:
        x = next(cursors[u])
        assert x % 8 < 3
        v = d["graph"][u][x % 8]
        if v < n:
            y = next(cursors[v])
            assert y % 8 >= 3 and d["intake"][v][y % 8-3] == u and y//8 == x//8
        yield u, x % 8, v
        u = v
    assert all(next(c, None) is None for c in cursors)


def past(incoming, receiver, end):
    """Least prefixes containing the queried receipt and all necessary issues."""
    size = [0]*len(incoming)
    stack = [(receiver, end)]
    while stack:
        u, stop = stack.pop()
        if size[u] >= stop:
            continue
        for j, v, paid in incoming[u]:
            if j >= stop:
                break
            if j >= size[u]:
                stack.append((v, paid))
        size[u] = stop
    assert size[receiver] == end
    return size


def frontier(d, words, cuts, buyers, initial):
    """Audit by full counts. Pending receipts attach to their addressees."""
    n = len(words)
    spare, pending = Counter(buyers), Counter()
    latest = list(initial)
    for u, (w, stop) in enumerate(zip(words, cuts, strict=True)):
        for x in w[:stop]:
            door = x % 8
            if door < 3:
                latest[u] = door
                spare[u] -= 1
                v = d["graph"][u][door]
                if v < n:
                    pending[v] += 1
            else:
                spare[u] += 1
                pending[u] -= 1
    assert all(v >= 0 for v in spare.values()) and all(v >= 0 for v in pending.values())
    return latest, tuple(sorted((spare+pending).elements())), pending
