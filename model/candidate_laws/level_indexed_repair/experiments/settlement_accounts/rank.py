"""An integer descent on individual issues and receipts, independent of their total order."""

from collections import Counter, deque
from pathlib import Path
import runpy

account = runpy.run_path(str(Path(__file__).with_name("accounts.py")))


def weights(books):
    near = {h: row[0] for h, row in books.items()}
    distance = {h: 1 for h, peers in near.items() if any(v not in books for v in peers)}
    queue = deque(distance)
    while queue:
        h = queue.popleft()
        for v in near[h]:
            if v in books:
                assert h in near[v]
                if v not in distance:
                    distance[v] = 1 + distance[h]
                    queue.append(v)
    assert distance.keys() == books.keys()
    maximum = max(distance.values())
    ramp = [0]
    for i in range(1, maximum + 1):
        ramp.append(ramp[-1] + 3 ** (maximum - i))
    w = {h: ramp[d] for h, d in distance.items()}
    charge = {}
    phase = {}
    for h, peers in near.items():
        charge[h] = 3*w[h] - sum(w.get(v, 0) for v in peers)
        assert charge[h] > 0
        steps = [0]
        for v in peers:
            steps.append(steps[-1] + 3*w[h] - 3*w.get(v, 0) - charge[h])
        assert steps[-1] == 0
        phase[h] = tuple(x - min(steps) for x in steps[:-1])
    return {h: 3*x for h, x in w.items()}, phase, charge


def trace(data, reverse=False):
    """Match arrived tickets to already visible issues at a cut."""
    _, books, starts, sizes = data
    weight, phase, charge = weights(books)
    homes = sorted(books)
    hand = {h: x[1] for h, x in starts.items()}
    stock = {h: x[0] for h, x in starts.items()}
    writing = {h: iter(bytes.fromhex(books[h][2])) for h in homes}
    crossing = Counter()

    def local(h):
        return 2 * (weight[h] * max(stock[h]-1, 0) + phase[h][hand[h]])

    before = sum(map(local, homes))
    value = before
    step_count = 0
    for block in sizes:
        entries = [(h, next(writing[h])) for h, size in zip(homes, bytes.fromhex(block), strict=True)
                   for _ in range(size)]
        # Keep each local book in order. Change just the order of the stations.
        entries.sort(key=lambda pair: ((pair[1] & 7) >= 3, -pair[0] if reverse else pair[0]))
        for h, word in entries:
            slot = word & 7
            start = local(h)
            if slot < 3:
                assert hand[h] == slot and stock[h] > 1
                hand[h] = (slot+1) % 3
                stock[h] -= 1
                v = books[h][0][slot]
                if v in books:
                    crossing[h, v] += 1
                    step = start - local(h) - (2*weight[v]+1)
                    assert step == 2*charge[h]-1
                else:
                    step = start - local(h)
                    assert step == 2*charge[h]
            else:
                p = books[h][1][slot-3]
                assert crossing[p, h] > 0
                crossing[p, h] -= 1
                stock[h] += 1
                step = start - local(h) + 2*weight[h]+1
                assert step == (2*weight[h]+1 if stock[h] == 1 else 1)
            assert 0 < step <= value
            value -= step
            step_count += 1
        assert crossing.total() == 0 and value == sum(map(local, homes))
    assert max(stock.values()) <= 1
    return step_count, before, value


def check():
    results = {}
    for case in account["rows"]("cuts"):
        results[case[0]] = trace(case)
        assert results[case[0]] == trace(case, reverse=True)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
