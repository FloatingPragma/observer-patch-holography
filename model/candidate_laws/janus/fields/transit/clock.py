"""Check the transfer premises and exhibit a barrier that hides unequal intervals."""
from .reader import first_arrivals


def two_steps(chart):
    """Check that each length-two non-return path has a unique middle."""
    peers = []
    for i, row in enumerate(chart):
        if len(set(row)) != 3 or i in row or any(i not in chart[j] for j in row):
            raise ValueError("Expected three reciprocal contacts")
        next_row = [h for j in row for h in chart[j] if h != i]
        if len(set(next_row)) != 6 or set(row).intersection(next_row):
            raise ValueError("Ambiguous two-step relay")
        peers.append(next_row)
    return peers


def spread_bound(chart):
    """Multiplier of the physical width of a bin, conditional on prompt delivery."""
    diameter = max(len(log)-1 for log in first_arrivals(two_steps(chart)))
    return diameter, 3*diameter+1


def prompt(chart, costs, launch):
    """Earliest times for each distinct seal under positive stationary delays."""
    n = len(chart)
    best = [[0 if i == j else float("inf") for j in range(n)] for i in range(n)]
    for i, row in enumerate(chart):
        for j in row:
            if costs[i, j] <= 0:
                raise ValueError("Nonpositive delay")
            best[i][j] = costs[i, j]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                best[i][j] = min(best[i][j], best[i][k]+best[k][j])
    return [[launch[s]+best[s][h] for s in range(n)] for h in range(n)]


def barrier(chart, costs):
    """Assign completion times without changing a single accepted collection.

    This is a timing comparison on the recorded incidence, not a simulator.
    Every tested home has the same number of growth events.
    """
    logs = first_arrivals(chart)
    length, = {len(row) for row in logs}
    known = [{h} for h in range(len(chart))]
    times = [[0] for _ in chart]
    for r in range(1, length):
        new = []
        for i, row in enumerate(chart):
            # Self keeps its previous record. All earlier neighbour cuts must arrive.
            latest = max(times[j][r-1]+costs[j, i] for j in row)
            if latest <= times[i][-1]:
                raise ValueError("Non-increasing time")
            times[i].append(latest)
            merged = known[i].union(*(known[j] for j in row))
            if sorted(merged-known[i]) != logs[i][r]:
                raise ValueError("Different deliveries")
            new.append(merged)
        known = new
    return times
