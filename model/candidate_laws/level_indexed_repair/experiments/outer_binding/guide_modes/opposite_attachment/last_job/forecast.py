"""Forecast the last freely spendable grant from a held buyer and the surveyed doors."""

from collections import deque
from dataclasses import replace
from functools import cache
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
G = OLD["BASE"]
READ = run_path(str(HERE.parent / "read.py"))
CASES = {202: (216, 294, 300, 301, 354, 355, 582, 583), 3: (167, 184, 535, 643)}


@cache
def opening(level):
    survey = OLD["FORECAST"]["books"](level)
    late = json.loads((HERE.parent / "late.json").read_text())[str(level)]
    mesh = G["prepare"](level, placement=1)
    side = 21 if level == 202 else 9
    target, workers = READ["setup"](survey, side, True)
    sites = np.array(survey["sites"])
    hand = np.zeros_like(mesh.hand)
    hand[sites] = late["hands"][:-1]
    stock = np.zeros_like(mesh.stock)
    stock[sites[list(workers)]] = 1
    return (
        replace(mesh, hand=hand, stock=stock, mask=np.zeros_like(mesh.mask)),
        int(sites[side]),
        int(sites[target]),
    )


def loading(mesh, source, buyer, dose):
    """Choose legal native service permissions. Keep the buyer's last job pending."""
    stock, hand, near = mesh.stock.tolist(), mesh.hand.tolist(), mesh.near.tolist()
    stock[source] += dose
    script = []

    def issue(u):
        assert stock[u] >= 2
        v = near[u][hand[u]]
        stock[u] -= 1
        stock[v] += 1
        hand[u] = (hand[u] + 1) % 3
        script.append(u)
        return v

    ready = deque([source])
    while ready:
        u = ready.popleft()
        while stock[u] > 1:
            v = issue(u)
            if v not in (buyer, mesh.sink) and stock[v] == 2:
                ready.append(v)
    collected = stock[buyer]
    while stock[buyer] > 2:
        v = issue(buyer)
        while v not in (buyer, mesh.sink) and stock[v] > 1:
            v = issue(v)
    assert stock[buyer] == 2
    assert sum(max(0, n - 1) for n in stock[: mesh.sink]) == 1
    return script, stock, hand, collected


def prediction(mesh, buyer, stock, hand):
    """One surplus moves until a vacancy or the collector takes it."""
    hand = list(hand)
    u = buyer
    route = [u]
    while u != mesh.sink and stock[u] > 0:
        v = int(mesh.near[u, hand[u]])
        hand[u] = (hand[u] + 1) % 3
        route.append(v)
        u = v
    return route


def result(route):
    buyer = route[0]
    return (
        [i for i, u in enumerate(route) if i and u == buyer],
        len(route) - 1,
        route[-1],
    )


if __name__ == "__main__":
    for level, doses in CASES.items():
        mesh, source, buyer = opening(level)
        for n in doses:
            _, stock, hand, held = loading(mesh, source, buyer, n)
            print(
                level,
                n,
                held,
                hand[buyer],
                result(prediction(mesh, buyer, stock, hand)),
            )
