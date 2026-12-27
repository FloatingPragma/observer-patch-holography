"""What the first changes imply about a short-face reconstruction."""

from collections import Counter
from itertools import combinations


def cycles(links, row):
    first, last = row[0], row[-1]
    for peer in links[last]:
        if peer == first and len(row) >= 3 and row[1] < last:
            yield row
        elif len(row) < 6 and peer > first and peer not in row:
            yield from cycles(links, row+(peer,))


def reconstruct(links):
    """Only undirected neighbours. No rotation system, coordinates or supplied faces."""
    n = len(links)
    for h, row in enumerate(links):
        if len(row) != 3 or len(set(row)) != 3 or h in row or any(
                j not in range(n) or h not in links[j] for j in row):
            raise ValueError("Not a reciprocal cubic chart")
    reached = {0}
    queue = [0]
    for h in queue:
        for j in links[h]:
            if j not in reached:
                reached.add(j)
                queue.append(j)
    if len(reached) != n:
        raise ValueError("Disconnected")
    faces = [row for h in range(n) for row in cycles(links, (h,))]
    if any(len(row) not in (5, 6) for row in faces):
        raise ValueError("Different short faces")
    edges, corners = Counter(), Counter()
    for row in faces:
        for k, h in enumerate(row):
            a, b = row[k-1], row[(k+1) % len(row)]
            edges[tuple(sorted((a, h)))] += 1
            corners[h, *sorted((a, b))] += 1
    for h, row in enumerate(links):
        if any(edges[tuple(sorted((h, j)))] != 2 for j in row):
            raise ValueError("Edge incidence")
        if any(corners[h, a, b] != 1 for a, b in combinations(sorted(row), 2)):
            raise ValueError("Vertex link")
    return n-len(edges)+len(faces), Counter(map(len, faces))
