"""Use contact paths to bracket the same reports at two outside observers."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import runpy

M = runpy.run_path(str(Path(__file__).with_name("moving.py")))
TICKS = (0, 4, 8)


def clocks(paths, station, stop):
    """Each step contains an issue and a later reply on each named wire."""
    tally = Counter()
    stamps = [tally.copy()]
    last = 0
    for tick in range(1, stop+1):
        close = paths.receipts[station][3*tick-1]
        for j in range(last+1, close+1):
            if (station, j) not in paths.ask:
                continue
            payer, k = paths.ask[station, j]
            sent = paths.sends[station, payer][k]
            assert last < sent < j
            # Match both sides of the outbound ticket and the reply.
            arrival = next(i for i in paths.receipts[payer]
                           if paths.ask[payer, i] == (station, k))
            assert arrival < paths.sends[payer, station][k]
            tally[payer] += 1
        assert len(tally) == 3 and set(tally.values()) == {tick}
        stamps.append(tally.copy())
        last = close
    return stamps


def links(paths, a, b):
    u, start = a
    v, end = b
    j = paths.receipts[v][3*end-1] if end else 0
    flag = paths.index[u] << (len(paths.origins)*start)
    return bool(paths.after(v, j) & flag)


def bracket(paths, reader, targets, origin, stop):
    """No fitted delay, target date difference or target position enters the timer."""
    stamps = clocks(paths, reader, stop)
    cuts = [(reader, i) for i in range(stop+1)]

    def match(event):
        send = max(i for i, cut in enumerate(cuts) if links(paths, cut, event))
        back = min(i for i, cut in enumerate(cuts) if links(paths, event, cut))
        assert send <= back
        return stamps[send], stamps[back]

    start = match(origin)
    result = {}
    for event in targets:
        end = match(event)
        spans = {tuple(b[u]-a[u] for a, b in zip(start, end, strict=True))
                 for u in stamps[-1]}
        result[event], = spans
    return result


def joint(left):
    classes = defaultdict(list)
    for (a, (w, s)), (b, (v, t)) in product(left.items(), repeat=2):
        if s == t:
            assert (w+v) % 2 == 0
            classes[s, (w+v)//2].append((a, b))
    return classes


def order(paths, classes):
    order = set()
    for x, y in product(classes, repeat=2):
        for (u, v), (a, b) in product(classes[x], classes[y]):
            if links(paths, u, a) and links(paths, v, b):
                order.add((x, y))
                break
    return order


def cells(classes, le):
    """Count the four-point squares using the paired order only."""
    boxes = {(x, y): {z for z in classes if (x, z) in le and (z, y) in le}
             for x, y in le}
    tiles = []
    for (x, y), box in boxes.items():
        if len(box) == 4:
            u, v = box-{x, y}
            if (u, v) not in le and (v, u) not in le:
                tiles.append(box)
    return {key: sum(tile <= box for tile in tiles) for key, box in boxes.items()}


def trial(paths, line, base):
    origin = line[0], base
    targets = {(line[(s-w)//2], base+(s+w)//2): (w, s) for s, w in product(TICKS, repeat=2)}
    left = bracket(paths, line[-4], targets, origin, base+12)
    classes = joint(left)
    le = order(paths, classes)
    counts = cells(classes, le)
    prediction = {event: (s, w) for event, (w, s) in left.items()}
    # Averaging two w values gives 0,2,4,6,8. The original nine-class
    # rectangle is W <= 4. Keep and check the full fifteen as well.
    assert left == targets and len(classes) == 15
    small = {x for x in classes if x[1] <= 4}
    within = {pair for pair in le if set(pair) <= small}
    assert len(small) == 9 and len(within) == 36
    assert cells(small, within) == {pair: counts[pair] for pair in within}
    assert le == {(x, y) for x, y in product(classes, repeat=2)
                  if x[0] <= y[0] and x[1] <= y[1]}
    assert counts[(0, 0), (4, 4)] == counts[(0, 0), (8, 2)] == 2

    right = bracket(paths, line[4], targets, origin, base+12)
    assert right == prediction
    independent = {}
    for x, reps in classes.items():
        outcomes = {(right[a][0], (right[a][1]+right[b][1])//2) for a, b in reps}
        independent[x], = outcomes
    for (x, y), n in counts.items():
        s, w = independent[x]
        S, W = independent[y]
        assert (S-s)*(W-w) == 8*n
    return Counter(arms=len(left), comparisons=len(counts), positive=sum(n > 0 for n in counts.values()))


def check(key):
    data = M["load"](key)
    calibration, _ = M["fronts"](data)
    assert calibration is not None
    points, _ = calibration
    paths = M["P"]["Paths"](data, groups=17)
    results, observers = Counter(), []
    for _ in range(3):
        line = {x: u for u, (x, y) in points.items() if x+2*y == 0}
        assert sorted(line) == [-4, -2, 0, 2, 4] and line[0] == data["origin"]
        observers.append((line[-4], line[4]))
        for base in (4, 5):
            results.update(trial(paths, line, base))
        points = {u: (y, -x-y) for u, (x, y) in points.items()}
    paths.after.cache_clear()
    return results, observers


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("3", "reverse", "202"):
        print(case, check(case))
