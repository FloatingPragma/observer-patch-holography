"""Four preparations, six grant pairs and the next four return periods."""

from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ARMS = (
    HERE.parent
    if len(sys.argv) == 1 or sys.argv[1].startswith("--")
    else Path(sys.argv[1]).resolve()
)
C = run_path(str(ARMS / "check.py"))
P = C["P"]
BOOK = HERE / "pairs.json.gz"
OPEN = (
    (8, 21, 21, 23, 23, 3),
    (21, 38, 23, 3, 3, 3),
    (21, 23, 23, 23, 10, 3),
    (21, 21, 21, 38, 23, 3),
)
IDLE = (8, 23)
TOGGLE = ((IDLE, IDLE), ((8, 21), (8, 3)), ((21, 10), (21, 10)), ((21, 38), IDLE))


def pairs(word):
    return tuple(p for move in word for p in TOGGLE[move])


def thresholds(word):
    due = {u: [] for u in P["IDS"]}
    for j, pair in enumerate(pairs(word), 1):
        for u in pair:
            due[u].append((64 if u in IDLE else 48) * j)
    return due


def costs(word):
    return dict(Counter(u for pair in pairs(word) for u in pair))


# Bind only the local grant policy in a private copy of the previous replay.
P["simulate"].__globals__["thresholds"] = thresholds
assert P["triggers"].__globals__["thresholds"] is thresholds


def cases():
    return product((False, True), range(4), product(range(4), repeat=3))


def forecast(k, word):
    result = [k]
    for move in word:
        result.append(result[-1] ^ move)
    return result


def freeze():
    return sha256(
        bytes(n for p, k, w in cases() for n in (p, k, *w, *forecast(k, w)))
    ).hexdigest()


def decode(k, word, books):
    turns = [C["payer"](books[i], s) for i, s in [(0, 0), (7, 1)]]
    result = []
    for j in range(4):
        t = 24 + 128 * j
        p, q = [b[t : t + 20] for b in turns]
        assert p == p[:4] * 5 and q == q[:4] * 5
        result.append((C["period"](p[:4]) == 2) + 2 * (C["period"](q[:4]) == 2))
    assert result == forecast(k, word), (k, word, result)
    return result


if __name__ == "__main__":
    print(freeze())
