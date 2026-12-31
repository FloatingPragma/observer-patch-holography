"""What can release the selected stationary pair on the eight stripes?"""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "read.py"))
TABLE = READER["LAB"]["TABLE"]
STEP = READER["LAB"]["LAB"]["STEPS"]
ADD = READER["READ"]["add"]
REST = READER["frames"](3, 10)[2:6]


def depart(x, t, count):
    """Output at one site, extended to all integers to bound the legal subset."""
    h, k = TABLE[t % 2][x[1] % 8]
    start = h + (k if t % 4 < 2 else 0)
    sign = 1 if count > 0 else -1
    edges = Counter()
    for j in range(abs(count)):
        door = (start + sign*j - int(sign < 0)) % 3
        edges[ADD(x, STEP[door], 1-2*(t % 2))] += sign
    return edges


def advance(t, pair):
    """Subtract two counts from the rest comparison and propagate the difference."""
    missing = Counter()
    for x, k in Counter(pair).items():
        value = REST[t % 4][x]
        missing.update(depart(x, t, value))
        missing.subtract(depart(x, t, value-k))
    assert min(missing.values()) >= 0 and sum(missing.values()) == 2
    return tuple(sorted(missing.elements()))


def predecessors(t, target):
    """Every candidate must pay a direct contact of each destination."""
    choices = [[ADD(x, s, 2*(t % 2)-1) for s in STEP] for x in target]
    return {tuple(sorted(pair)) for pair in product(*choices) if advance(t, pair) == target}


def erased(t):
    return tuple(sorted(REST[t % 4].elements()))


def ancestors():
    """Fixed point check. Fail if even one more predecessor remains after eight."""
    layers = [{erased(t)} for t in range(4)]
    for _ in range(9):
        old = layers
        layers = [{p for y in old[(t+1) % 4] for p in predecessors(t, y)}
                  for t in range(4)]
        assert all(a <= b for a, b in zip(old, layers, strict=True))
    assert old == layers
    return layers


def audit():
    assert READER["frames"](3, 10)[6:10] == REST
    result = []
    for t, layer in enumerate(ancestors()):
        contacts, arrivals = [], []
        for pair in layer:
            contact = None
            for k in range(9):
                if contact is None and set(pair).intersection(REST[(t+k) % 4]):
                    contact = k
                if pair == erased(t+k):
                    break
                pair = advance(t+k, pair)
            assert pair == erased(t+k) and contact is not None
            contacts.append(contact)
            arrivals.append(k)
        result.append((len(layer), max(contacts), max(arrivals)))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(audit())
