"""Decode a finite source profile from the outside of a measured cyclic apparatus."""

from itertools import combinations


def signatures(codes, candidates):
    """Greedily resolve pairs, preferring shorter programmes and then smaller IDs."""
    unresolved = set(combinations(candidates, 2))
    chosen = []
    for _ in range(3):
        best = None
        for caller, rows in codes.items():
            known = set()
            for i in range(len(rows[candidates[0]])):
                known.update(
                    pair for pair in unresolved if rows[pair[0]][i] != rows[pair[1]][i]
                )
                key = len(known), -(i + 1), -int(caller)
                if known and (best is None or key > best[0]):
                    best = (key, caller, i + 1, known.copy())
        if best is None:
            break
        _, caller, grants, resolved = best
        chosen.append([int(caller), grants])
        unresolved.difference_update(resolved)
    return chosen, sorted(unresolved)


def forecast(caller, funded, inside, bench, physical_collector, limit, gross=False):
    """Use one blank calibration, varying only the candidate deposited homes."""
    occupied = {}
    cursor = {}
    answers = []
    for _ in range(limit):
        u = caller
        inward = 0
        while not physical_collector(u):
            loaded, doors = bench(u)
            if not occupied.setdefault(u, loaded or u in funded):
                occupied[u] = True
                break
            i = cursor.get(u, 0)
            v = doors[i]
            cursor[u] = (i + 1) % 3
            if gross:
                inward += int(u not in inside and v in inside)
            else:
                inward += int(v in inside) - int(u in inside)
            u = v
        answers.append(inward)
    return answers


def outside_read(words, roster, fringe, inside):
    """Positive means the exterior observers paid more into the cut."""
    paid = received = 0
    for u in fringe:
        for w in bytes.fromhex(words.get(str(u), "")):
            port = w % 8
            assert port < 6
            if port < 3:
                paid += roster[str(u)]["doors"][port] in inside
            else:
                received += roster[str(u)]["incoming"][port - 3] in inside
    return paid - received
