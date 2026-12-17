"""Compare both orientations on one sender clock, with bounded signal preparation."""

from itertools import pairwise, permutations

import networkx as nx
import numpy as np
from scipy.stats import beta

from .... import records, replay
from ....charge import release as law
from ....passage import route
from .. import junction
from . import echo

N = 2**32


def prepare(k, sender, mark, reverse):
    j = junction.selection(k)
    stock = dict.fromkeys(range(len(j.homes)), 0)
    stock[sender] = mark
    step = -1 if reverse else 1
    return law.Sector(j.edges[::step], stock, j.field[::step])


def direct(s, tips):
    """Match the direct sharp path by adjacent load records. Use no one-way timestamps."""
    graph = nx.Graph(s.edges)
    steps = []
    for a, b in pairwise((*tips, tips[0])):
        steps.extend(pairwise(nx.shortest_path(graph, a, b)))
    gates = tuple(echo.operators(s))
    x = tips[0]
    elapsed = -1
    entered = None
    centre = []
    sender = 0
    prob = 1.
    while steps:
        for group, u in zip(s.layers, gates, strict=True):
            seats = {i for e in group for i in s.edges[e]}
            if elapsed == -1 and x not in seats:
                continue
            elapsed += 1
            if elapsed and tips[0] in seats:
                sender += 1
            a, b = steps[0]
            assert x == a
            if any(set(s.edges[e]) == {x, b} for e in group):
                steps.pop(0)
                if x == 0:
                    centre.append(elapsed-entered)
                if b == 0:
                    entered = elapsed
                prob *= abs(u[b, x])**2
                x = b
                if not steps:
                    return sender, elapsed, centre, float(prob)
            else:
                prob *= abs(u[x, x])**2


def return_bins(s, tips, *, sharp):
    """All histories of the required tip order, without the direct path filter.

    Reject failure to launch and any intervening tip hit. A tip hit collapses
    to one seat. Distinct records of when it happened add as probabilities.
    """
    sender, b, c = tips
    gates = tuple(echo.operators(s, generator=True))
    stages = (b, c, sender)
    n = len(s.words)
    # Each live record carries its next required tip and an unnormalized amplitude
    # or, in the sharp experiment, a distribution of observed placements.
    paths = [(0, np.eye(n)[sender])]
    visits = -1
    answer = []
    while True:
        for group, u in zip(s.layers, gates, strict=True):
            seats = {i for e in group for i in s.edges[e]}
            if visits == -1 and sender not in seats:
                continue
            if sender in seats:
                visits += 1
            later = []
            returned = 0.
            for stage, v in paths:
                w = abs(u)**2 @ v if sharp else u @ v
                target = stages[stage]
                if target in seats and w[target] != 0:
                    if target == sender:
                        returned += w[target] if sharp else abs(w[target])**2
                    else:
                        later.append((stage+1, w[target]*np.eye(n)[target]))
                for home in seats.intersection(tips):
                    w[home] = 0
                if np.any(w):
                    later.append((stage, w))
            if sender in seats:
                answer.append(float(returned))
                if visits == 12:
                    return np.array(answer)
            paths = later


def histograms(data):
    """Keep the original direct draws. Read a separate bank through sender service 12."""
    rng = np.random.default_rng(140802)
    for row in data["readings"]:
        tips = row["tips"]
        s = prepare(row["length"], tips[0], row["mark"], row["reverse"])
        for key in ("sharp", "tips_only"):
            p = return_bins(s, tips, sharp=key == "sharp")
            rounded = np.round(p, 14)
            row[key] = rng.multinomial(N, np.r_[rounded, 1-rounded.sum()]).tolist()
    return data


def experiment():
    rng = np.random.default_rng(1803945)
    results = []
    for k in (2, 3):
        for tips in permutations((k, 2*k, 3*k)):
            for reverse in (False, True):
                for mark in (5, 1, 4):
                    s = prepare(k, tips[0], mark, reverse)
                    visits, elapsed, turns, p = direct(s, tips)
                    results.append(dict(length=k, tips=list(tips), reverse=reverse, mark=mark,
                                        services=visits, counts=elapsed, turns=turns,
                                        hits=int(rng.binomial(N, round(p, 14)))))
    return histograms(dict(collider=replay.VERSION, manifest=route.lens.stream.PIN,
                           copies=N, readings=results))


def interval(hits):
    tail = .01/(2*72)
    lo = beta.ppf(tail, hits, N-hits+1) if hits else 0
    hi = beta.isf(tail, hits+1, N-hits) if hits < N else 1
    return max(0., lo-1e-11), min(1., hi+1e-11)


if __name__ == "__main__":
    data = experiment()
    records.save("dimer/exchange/echo/tours.json", data)
    for k in (2, 3):
        for t in (3*k, 3*k+1):
            hits = [x["hits"] for x in data["readings"] if x["length"] == k and x["services"] == t]
            print(k, t, len(hits), min(hits), max(hits))
