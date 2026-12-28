"""Check an integer witness for a stationary reading of the registered direct tickets.
All coordinates are assignments reconstructed from books, in units of observer 6's
credit. A witness is specific to these records, gates, and detector resolution.
"""

from collections import deque
from read_beams import book, incidence


def fit_straight(initial, raw, measurements):
    records, _, _, sent, hit, dag, _ = incidence(initial, book(raw))
    # One unit on this integer grid is 1/300 of observer 6's credit.
    # Test one common flight duration of 1/3 credit and one ratio of 11/10;
    # the two origins are free. Each distinct causal event is separated by
    # at least 1/100 credit. The right end of a clock window stays open.
    n = len(records)
    origins = {6: n, 9: n + 1}
    outgoing = [[] for _ in range(n + 2)]
    for i, children in enumerate(dag[0]):
        outgoing[i].extend((j, 3) for j in children)
    for i, (home, _, credit, *_) in enumerate(records):
        if home not in origins:
            continue
        gain = 300 if home == 6 else 330
        lo = (credit - initial[home]["credit"]) * gain
        outgoing[origins[home]].append((i, lo))
        outgoing[i].append((origins[home], -(lo + gain - 3)))
    tickets = 0
    for home, (paths, stamps) in measurements.items():
        direct = (6, 1, 2, 9) if home == 6 else (9, 2, 1, 6)
        for path, (depart, _, arrival, _) in zip(paths, stamps):
            if path != direct:
                continue
            start, end = sent[depart], hit[arrival]
            outgoing[start].append((end, 100))
            outgoing[end].append((start, -100))
            tickets += 1
    # Construct integer event assignments for constraints time[j] ≥ time[i]+d.
    times = [0] * len(outgoing)
    work = deque(range(len(outgoing)))
    pending = set(work)
    depth = [0] * len(outgoing)
    while work:
        i = work.popleft()
        pending.remove(i)
        for j, gap in outgoing[i]:
            candidate = times[i] + gap
            if times[j] >= candidate:
                continue
            times[j] = candidate
            depth[j] = depth[i] + 1
            if depth[j] >= len(outgoing):
                raise ValueError("Inconsistent positive cycle")
            if j not in pending:
                work.append(j)
                pending.add(j)
    # Independent certificate check against every individual constraint.
    assert all(
        times[j] - times[i] >= d for i, edges in enumerate(outgoing) for j, d in edges
    )
    return dict(
        events=n,
        straightComparisons=tickets,
        scale=300,
        gain6=300,
        gain9=330,
        straightDelay=100,
        minCausalStep=3,
        origin9Minus6=times[origins[9]] - times[origins[6]],
    )
