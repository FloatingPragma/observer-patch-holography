"""Build the four pairs from whole turns on the physical Level 202 chart."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE.parent / "directions.py"))
C, W, Q = (lab[k] for k in ("DOORS", "WORKING", "CENTER"))
X, A, D = 32676889, 32676866, 32676894
neutral = {v for u in Q for v in C(u) if W(v)}
mono = {
    v: sum(Q.get(u, 0) for u in C(v)) // 3
    for v in neutral
    if abs(sum(Q.get(u, 0) for u in C(v))) == 3
}
panel = set(Q) | neutral
data = json.loads((HERE / "turns.json").read_text())
residents = set(data["odd"])
turns = {"opposite": Q | mono, "odd": dict.fromkeys(residents, 1)}
for key in ("equal", "three"):
    turns[key] = {int(u): v for u, v in data[key].items()}


def difference(z):
    nodes = z.keys() | {v for u in z for v in C(u)}
    return Counter(
        {
            u: k
            for u in sorted(nodes)
            if W(u) and (k := 3 * z.get(u, 0) - sum(z.get(v, 0) for v in C(u)))
        }
    )


def menus():
    result = {"blank": {}, "positive": {A: 1}, "negative": {D: 1}}
    for name, z in turns.items():
        y = difference(z)
        base = Counter()
        if name == "three":
            # Offset the two readings -23 and -26 to +2 and -1 on one opening.
            base.update((sorted(u for u, v in Q.items() if v == 1) * 2)[:25])
        result[name + "/left"] = dict(+y + base)
        result[name + "/right"] = dict(-y + base)
    return result


def opening():
    # Choose the final door of a complete turn towards the exterior.
    pending = residents.copy()
    hand = {X: 2}
    while pending:
        wave = {
            u: next(k for k, v in enumerate(C(u)) if v not in pending)
            for u in pending
            if any(v not in pending for v in C(u))
        }
        assert wave
        hand.update({u: (k + 1) % 3 for u, k in wave.items()})
        pending -= wave.keys()
    hand.update({A: 0, D: 2, 32676893: 1})
    assert C(A)[hand[A]] == C(D)[hand[D]] == X
    for u in residents:
        seen = set()
        while u in residents:
            assert u not in seen
            seen.add(u)
            u = C(u)[hand[u] - 1]
    return hand
