"""Exact, all-outcome appointment and strict counts by local variable elimination."""

from collections import defaultdict
from fractions import Fraction

from .detector import table

# In a sharp trial a single carries one of these reference conditions.
# A stationary formed half is encoded by its actual formation event number.
HOME, MOVED_HOME, MOVED_FORMED, BIRTH = 1, 3, 4, 5


def load(code):
    return code if code <= 2 else 1


def moved(code):
    if code >= 4:
        return MOVED_FORMED
    return MOVED_HOME if code == HOME else code


def distribution(initial, ordered, cone, target):
    """Eliminate a home when it cannot affect the queried terminal measurement."""
    active = set(target)
    operations = []
    for k in sorted(cone, reverse=True):
        a, b = ordered[k]
        if a not in active and b not in active:
            raise ValueError("Extraneous offer in the causal past")
        keep = tuple(sorted(active))
        active.update((a, b))
        support = tuple(sorted(active))
        operations.append(
            (
                k,
                support.index(a),
                support.index(b),
                tuple(support.index(i) for i in keep),
            )
        )
    counts = {tuple(initial[i] for i in sorted(active)): 1}
    for k, a, b, keep in reversed(operations):
        out = defaultdict(int)
        for key, n in counts.items():
            x, y = key[a], key[b]
            d = abs(load(x) - load(y))
            word = list(key)
            if d == 2:
                word[a] = word[b] = BIRTH + k
            out[tuple(word[j] for j in keep)] += n if d == 1 else 2 * n
            if d == 1:
                word[a], word[b] = moved(y), moved(x)
                out[tuple(word[j] for j in keep)] += n
        counts = out
    scale = 2 ** len(operations)
    if sum(counts.values()) != scale:
        raise ArithmeticError("The local distribution lost mass")
    sites = sorted(target)
    return {
        tuple(w[sites.index(i)] for i in target): Fraction(n, scale)
        for w, n in counts.items()
    }


def gates(board, ordered):
    """Classify proposed routes from the ballots and fixed charts, before checking stock."""
    rows = board["primary_rows"]
    mouths = board["mouths"].tolist()
    graph = board["neighbors"].tolist()
    reverse = board["reverse"]
    active = {tuple(sorted(edge)) for edge in ordered}
    ballot = [int.from_bytes(r[14:22], "little") for r in rows]
    targets = [4 * (i // 4) + (0 if i % 4 == 3 else 3) for i in range(len(rows))]
    eligible = {i for i, j in enumerate(targets) if (min(i, j), max(i, j)) in active}
    winners = {}
    for i in sorted(eligible, key=ballot.__getitem__):
        winners[i // 4] = i
    routes = []
    for i, j in enumerate(targets):
        s = graph[i].index(j)
        t = int(reverse[i, s])
        if i not in eligible:
            gate = 4
        elif winners[i // 4] != i:
            gate = 7
        elif any(
            table()["frame"][(*sorted(mouths[k]), mouths[k][u])] == 255
            for k, u in ((i, s), (j, t))
        ):
            gate = 5
        else:
            gate = 1
        routes.append((j, gate))
    return routes


def exact(board, ordered):
    """Linearity gives counts even for dependent readings. A disjoint subset bounds any residual."""
    initial = board["primary_rows"][:, 0].tolist()
    cones = [set() for _ in initial]
    primary = Fraction()
    terminal = Fraction()
    anchor = None
    candidates = []

    def final(*sites):
        return distribution(
            initial, ordered, set.union(*(cones[i] for i in sites)), sites
        )

    def strict(a, b):
        observed = final(a, b)
        return observed.get((0, 2), Fraction()) + observed.get((2, 0), Fraction())

    for k, (a, b) in enumerate(ordered):
        primary += strict(a, b)
        cones[a] = cones[b] = cones[a] | cones[b] | {k}
    for a, b in ordered:
        p = strict(a, b)
        if p:
            candidates.append((p, a, b))
            if anchor is None:
                anchor = {"pair": [a, b], "probability": str(p)}
        terminal += p
    seen = set()
    none = Fraction(1)
    selected = 0
    for p, a, b in sorted(candidates, reverse=True):
        if seen.isdisjoint(cones[a]) and seen.isdisjoint(cones[b]):
            none *= 1 - p
            selected += 1
            seen.update(cones[a], cones[b])
    via_endpoint = sum(Fraction(x * x, 2) for x in initial)
    status = [Fraction() for _ in range(12)]
    grants = [Fraction() for _ in range(3)]
    for i, (j, gate) in enumerate(gates(board, ordered)):
        home = final(i)
        via_endpoint -= sum(load(x) ** 2 * p / 2 for (x,), p in home.items())
        for (x,), p in home.items():
            if x in (0, 2):
                status[2] += p
            elif x in (MOVED_HOME, MOVED_FORMED):
                status[6 + x] += p
            else:
                # Determine custody on a strict birth and protect unrelated formed receivers.
                mate = None
                query = [i]
                if x >= BIRTH:
                    a, b = ordered[x - BIRTH]
                    mate = a + b - i
                    query.append(mate)
                if gate in (1, 5) and j != mate:
                    query.append(j)
                masses = final(*query) if len(query) > 1 else home
                for key, q in masses.items():
                    if key[0] != x:
                        continue
                    if mate is not None and key[1] != x:
                        code = 11
                    elif mate is not None and i > mate:
                        code = 3
                    elif gate in (1, 5) and j != mate and key[-1] >= MOVED_FORMED:
                        code = 8
                    else:
                        code = gate
                    status[code] += q
                    if code == 1:
                        grants[1 if x == HOME else 2] += q
    if (
        via_endpoint != primary
        or sum(status) != len(initial)
        or status[1] != sum(grants)
    ):
        raise ArithmeticError("Endpoint and appointment tallies disagree")
    return {
        "mean_strict": str(primary),
        "mean_strict_left": str(terminal),
        "one_residual_pair": anchor,
        "max_dependencies_per_home": max(map(len, cones)),
        "mean_appointment_status": list(map(str, status)),
        "mean_acquired_held_formed": list(map(str, grants[1:])),
        "disjoint_pairs": selected,
        "no_residual_probability_upper": str(none),
    }
