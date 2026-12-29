"""Recover the named natural gate and find reference paths in its actual ready doors."""

from collections import Counter, deque
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
NATIVE = run_path(
    str(HERE.parents[1] / "absorbers/recombine/circulation/natural/capture.py")
)
BASE, CONT = NATIVE["BASE"], NATIVE["C"]


def specimen(cut=330):
    opening = BASE["prepare"](202, seed=1480)
    sample = NATIVE["load"](NATIVE["ENSEMBLE"])["1480"]
    bank = BASE["Settlement"](opening)
    bank.advance(limit=sample["firstCut"])
    names = {
        2 * j + i: str(2 * h + i) for j, h in enumerate(opening.names) for i in (0, 1)
    }
    ids = {name: j for j, name in names.items()}
    walk = sample["lastWalk"]
    for ticket in walk[:cut]:
        u = ids[ticket[0]]
        assert bank.stock[u] == 2
        prior = int(bank.debit[u])
        while bank.debit[u] == prior:
            bank.advance(limit=1)
        word = int(bank.words(u)[-1])
        v = int(bank.near[u, word % 8])
        assert [
            names[u],
            names[v],
            word,
            int(bank.words(v)[-1]),
            int(bank.debit[u]),
            int(bank.credit[v]),
        ] == ticket
    path = [ids[t[0]] for t in walk[cut:350]]
    assert path[-20:-16] == [1459, 1582, 1711, 1840] and path[-2:] == [3249, 3432]
    assert (
        bank.credit[path[0]] == walk[cut - 1][5]
        and bank.debit[path[0]] + 1 == walk[cut][4]
    )
    return bank, path, names


def first_reference(bank, source, science, limit=36):
    """Follow the unmodified cyclic doors to the receiver without crossing the science arm."""
    counts = Counter()
    route = [source]
    for _ in range(limit):
        u = route[-1]
        door = (int(bank.hand[u]) + counts[u]) % 3
        counts[u] += 1
        v = int(bank.near[u, door])
        route.append(v)
        if v == science[-1]:
            return route
        if v in science[:-1] or v == bank.a.sink:
            break
    raise ValueError(f"No separate reference from {source}")


def guided_path(bank, science, extra=0):
    """Use the next source door and find a simple disjoint pilot of the requested length."""
    u = science[0]
    assert bank.near[u, bank.hand[u]] == science[1]
    start = int(bank.near[u, (int(bank.hand[u]) + 1) % 3])
    target = science[-1]
    blocked = {*science[:-1], bank.a.sink}
    distance = {target: 0}
    queue = deque(distance)
    while queue:
        u = queue.popleft()
        for peer in bank.near[u]:
            v = int(peer)
            if v not in distance and v not in blocked:
                distance[v] = distance[u] + 1
                queue.append(v)

    def visit(route, left):
        u = route[-1]
        if u == target:
            return route if left == 0 else None
        for peer in bank.near[u]:
            v = int(peer)
            if v not in route and v in distance and distance[v] < left:
                found = visit([*route, v], left - 1)
                if found is not None:
                    return found
        return None

    route = visit([start], distance[start] + extra)
    assert route
    return route
