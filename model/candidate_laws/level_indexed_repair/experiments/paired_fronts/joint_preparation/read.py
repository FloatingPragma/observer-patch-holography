"""Forecast eight-payment arrivals from the contact chart, then check paid tickets."""

from collections import Counter, deque
from gzip import decompress
from itertools import product
import json
from math import prod
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FRONTS = HERE.parent
ROUTES = run_path(str(FRONTS / "routes.py"))
FACTORS = ((-1, 0, 1),) * 2 + ((1, -1, 0),) * 6
BASE = [1, 4, 6, 4, 1]


def multiplicities(word):
    delta = prod(f[d] for f, d in zip(FACTORS, word, strict=True))
    return 1 + delta, 1 - delta


def check_settings():
    tables = [Counter(), Counter()]
    weights = Counter()
    for word in product(range(3), repeat=8):
        pair = multiplicities(word)
        weights[pair] += 1
        for shell in range(8):
            fixed = shell, word[:shell] + word[shell + 1:]
            for table, copies in zip(tables, pair, strict=True):
                table[fixed] += copies
    assert weights == {(1, 1): 6305, (0, 2): 128, (2, 0): 128}
    assert tables[0] == tables[1]
    assert len(tables[0]) == 8 * 3**7 and set(tables[0].values()) == {3}


def forecast(key):
    # setup() reads beacon and contact calibration, never the shell-flight tickets.
    near, order, menu = ROUTES["setup"](key)
    source = menu[0][0]
    banks = [row[1] for row in menu[::2]]
    distance = {source: 0}
    queue = deque([source])
    while queue:
        u = queue.popleft()
        if distance[u] == 8:
            continue
        for v in near[u]:
            if v in near and v not in distance:
                distance[v] = distance[u] + 1
                queue.append(v)

    predicted = {u: [0, 0] for u in distance if distance[u] == 8}

    def follow(u, word):
        if len(word) == 8:
            for i, copies in enumerate(multiplicities(word)):
                predicted[u][i] += copies
            return
        for door, v in enumerate(near[u]):
            if distance.get(v) == len(word) + 1:
                follow(v, (*word, door))

    follow(source, ())
    outside = predicted.keys() - set(banks[0]) - set(banks[1])
    held = min(outside, key=lambda u: (-abs(predicted[u][0] - predicted[u][1]), u))
    return near, order, source, banks, distance, predicted, held


def check_panel(key, predict_only):
    near, order, source, banks, distance, predicted, held = forecast(key)
    print(f"Level {key}, held observer {held}: {predicted[held]} predicted.")
    if predict_only:
        return
    archive = json.loads(decompress((FRONTS / f"shells-{key}.json.gz").read_bytes()))
    assert archive["source"] == source
    counts = {u: [0, 0] for u in predicted}
    for word, paid in zip(product(range(3), repeat=8), archive["tickets"], strict=True):
        path, initial = ROUTES["unpack"](near, order, source, paid)
        assert all(door == word[distance[u]] for u, door in initial.items())
        assert len(paid) == 8 or path[-1] not in near
        if len(paid) == 8 and path[-1] in counts:
            for i, copies in enumerate(multiplicities(word)):
                counts[path[-1]][i] += copies
    assert counts == predicted
    plus, minus = zip(*(counts[u] for u in banks[0]), strict=True)
    assert [counts[u] for u in banks[1]] == [[v, v] for v in BASE]
    expected = {
        "3": ((1, 5, 5, 5, 0), (1, 3, 7, 3, 2), 1442, [3, 5]),
        "202": ((1, 4, 6, 3, 1), (1, 4, 6, 5, 1), 1848, [8, 4]),
    }
    assert (plus, minus, held, counts[held]) == expected[key]
    print(f"Positive bank {banks[0]}: {plus} / {minus}")
    print(f"Opposite bank {banks[1]}: {BASE} in both. Held counts verified.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--predict"]):
        raise SystemExit("Enable assertions. --predict uses only the earlier calibration.")
    check_settings()
    for panel in ("3", "202"):
        check_panel(panel, bool(sys.argv[1:]))
