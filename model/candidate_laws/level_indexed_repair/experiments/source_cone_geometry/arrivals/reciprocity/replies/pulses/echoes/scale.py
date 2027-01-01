"""Calibrate two phase tables up to opening-specific gains."""

from collections import Counter
from pathlib import Path
from runpy import run_path

O = run_path(str(Path(__file__).with_name("outside.py")))
START = 329
LENGTHS = (144, 321, 321, 321)
SIZE = sum(LENGTHS)


def pairs():
    """Find both phases from the history ending at each call, with no supplied shift."""
    records = {(row["code"], row["message"]): O["instruments"](row)[0]
               for row in O["rows"]() if not row["reverse"]}
    training = [(records[0, b],) for b in range(3)]
    first, second = O["template"](training, 0)
    seen = {}
    for key, (a, b) in records.items():
        seen[key] = []
        for t in range(START, 590):
            (_, l), = first[a[t-144:t]]
            (pattern, r), = second[b[t-321:t]]
            seen[key].append((l, 144+321*pattern+r))
    return seen, records


def connections(seen, n):
    """Compare successive log increments across n gaps, dropping one gain per opening."""
    adj = [set() for _ in range(SIZE)]
    for matches in seen.values():
        assert 1 <= n <= len(matches)
        for (u, v), (p, q) in zip(matches[:n-1], matches[1:n]):
            assert p == (u+1) % 144
            assert q == v+1-(321 if (v-144) % 321 == 320 else 0)
            adj[u].add(v)
            adj[v].add(u)
    return adj


def distances(graph, start):
    queue = [start]
    dist = {start: 0}
    for v in queue:
        for u in graph[v]:
            if u not in dist:
                queue.append(u)
                dist[u] = 1+dist[v]
    return dist


def certificate():
    seen, records = pairs()
    out = []
    for n in (209, 210, 211):
        graph = connections(seen, n)
        unseen = set(range(SIZE))-distances(graph, 0).keys()
        assert all(not graph[k] for k in unseen)
        out.append(sorted(unseen))
    # A nonconstant table can assign the missing phase twice the usual
    # duration at 209. It is compared at 210.
    absent = set(range(SIZE))-{k for row in seen.values() for pair in row[:209] for k in pair}
    assert len(absent) == 1
    assert absent <= {k for row in seen.values() for k in row[209]}
    eccentricities = Counter(max(distances(graph, v).values()) for v in range(SIZE))
    a, b = records[0, 0]
    ticks = [3-a[t]-b[t] for t in (371, 515)]
    assert seen[0, 0][371-START][0] == seen[0, 0][515-START][0]
    return out, sorted(absent), eccentricities, ticks


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(certificate())
