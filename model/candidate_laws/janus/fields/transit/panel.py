"""How many listeners need an additional comparison before their first two merges?"""
from .reader import first_arrivals


def components(chart, listeners):
    """Union the three senders at each monitored receiver."""
    names = list(range(len(chart)))
    for i in listeners:
        pool = {names[j] for j in chart[i]}
        names = [min(pool) if tag in pool else tag for tag in names]
    return names


def widths(chart, listeners):
    """Diameter in direct sender comparisons, not contact distance."""
    adjacent = [set() for _ in chart]
    for i in listeners:
        for j in chart[i]:
            adjacent[j].update(k for k in chart[i] if k != j)
    return max(len(log)-1 for log in first_arrivals(adjacent))


# Finite witnesses, found by preferring triples in three distinct components
# and comparing diameters among 2000 runs with varying choices at ties.
PANELS = {
    20: (0, 1, 2, 4, 6, 13, 15, 16, 18, 19),
    80: (1, 3, 4, 9, 11, 12, 14, 16, 18, 22, 23, 26, 27, 28, 31, 33, 38, 40,
         41, 44, 45, 47, 48, 50, 51, 52, 55, 57, 58, 59, 60, 63, 64, 67, 68,
         73, 75, 76, 78, 79),
}


def cut_witness(chart, listeners):
    """A positive stationary delay family hidden from a disconnected panel."""
    labels = components(chart, listeners)
    if len(set(labels)) == 1:
        raise ValueError("Every sender is linked")
    return {(i, j): 1 + int(labels[j] != labels[0]) for i, row in enumerate(chart) for j in row}
