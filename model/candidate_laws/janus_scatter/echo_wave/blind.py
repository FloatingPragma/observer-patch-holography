"""Blind survey. These functions never receive a contact chart during calibration."""
from math import sqrt

import numpy as np


def correlate(when, x, answers):
    """Rows are launch slots. Columns are candidate respondents in local slot order."""
    count, m = x.shape
    if answers.shape != (count, m, 2) or when.shape != (count, m//3):
        raise ValueError("Wrong number of slots or answers")
    if not np.isin(when, (2, 3)).all():
        raise ValueError("Unknown launch")
    if not np.isin(x, (-1, 1)).all() or not np.isin(answers, (-1, 1)).all():
        raise ValueError("Expected signs")
    selected = np.repeat(when, 3, axis=1)
    return sum((x.astype(np.int64)*(selected == r)).T @ answers[:, :, r-2] for r in (2, 3))


def infer(when, x, answers):
    """Do not resolve ambiguities by rank, by eye or with the true chart."""
    scores = correlate(when, x, answers)
    links = scores > len(x)/(2*sqrt(5))
    if not np.all(links.sum(axis=1) == 1):
        raise ValueError("Unresolved contact")
    edge = links.argmax(axis=1)
    slots = np.arange(len(edge))
    peers = np.sort((edge//3).reshape(-1, 3), axis=1)
    if (np.any(edge[edge] != slots) or np.any(edge//3 == slots//3)
            or np.any(np.diff(peers, axis=1) == 0)):
        raise ValueError("Not a simple reciprocal chart")
    return edge, int(scores[links].min()), int(scores[~links].max())


def crossing(edge, when, x, answers):
    """First the single registered contact, then the descriptive pooled counts."""
    products = x[:, :, None]*answers[:, edge]
    rows = []
    for r in (2, 3):
        at = np.repeat(when == r, 3, axis=1)
        one = products[at[:, 0], 0]
        all_slots = products[at]
        rows.append(dict(r=r, count=len(one), sums=one.sum(axis=0).tolist(),
                         slots=len(all_slots), totals=all_slots.sum(axis=0).tolist()))
    return rows
