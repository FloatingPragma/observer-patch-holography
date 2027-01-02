"""What reaches the other reader? Traverse the original credits without dates."""

from collections import defaultdict, deque


PLANS = {
    (63445, 6, 3): ({25: 29, 33: 38}, {30: 25, 39: 34}),
    (63445, 6, 21): ({34: 29}, {29: 33}),
    (63446, 22, 35): ({33: 23, 36: 26}, {24: 33, 27: 38}),
    (63448, 12, 3): ({14: 15}, {17: 15}),
    (63448, 12, 15): ({15: 17}, {17: 14}),
}


def prior(books, source, receiver):
    # Each incoming comparison contributes its sender's final credit,
    # together with the recipient's own preceding credit if present.
    need = {}
    later = defaultdict(list)
    for u, (_, got, _) in enumerate(books):
        for i, ticket in enumerate(got, 1):
            v = ticket[0]
            sent, _ = books[v][2][ticket]
            need[u, i] = int(i > 1)+int(sent > 0)
            if i > 1:
                later[u, i-1].append((u, i))
            if sent:
                later[v, sent].append((u, i))
    ready = deque(key for key, n in need.items() if not n)
    latest = defaultdict(int)
    while ready:
        a = ready.popleft()
        if a[0] == source:
            latest[a] = a[1]
        for b in later[a]:
            latest[b] = max(latest[b], latest[a])
            need[b] -= 1
            if not need[b]:
                ready.append(b)
    assert not any(need.values())
    return [latest[receiver, i+1] for i in range(len(books[receiver][1]))]


def check(cases, readers, archive):
    books = {d["options"]["seed"]: readers(d) for d in cases[::2] if d["options"]["level"] == 0}
    assert len(archive) == len(PLANS)
    count = 0
    for result, ((seed, even, odd), marks) in zip(archive, PLANS.items(), strict=True):
        assert result["seed"] == seed and result["readers"] == [even, odd]
        for u, v, wanted, actual in zip((even, odd), (odd, even), marks, result["reports"], strict=True):
            assert actual == prior(books[seed], v, u)
            assert all(actual[i-1] == x for i, x in wanted.items())
            count += len(actual)
    return count
