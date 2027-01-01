"""Fit both releases with identical dates on every contact except 33 to 16."""
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def paired(panel, maps=None):
    links = defaultdict(set)
    degree = Counter()
    roster = {int(u): v for u, v in panel["roster"].items()}
    for arm in ("early", "late"):
        sent, received = set(), set()
        # Equal order labels identify corresponding contacts across copies.
        pairs = {}
        for k, word in panel["arms"][arm]["words"].items():
            u = int(k)
            count = [0]*6
            prev = None
            for i, op in enumerate(bytes.fromhex(word), 1):
                count[op] += 1
                recv = int(op >= 3)
                v = roster[u][recv][op % 3]
                a, b = (v, u) if recv else (u, v)
                key = (a, b, count[op], arm if (a, b) == (33, 16) else "")
                pairs[u, i] = key, recv
                if recv:
                    assert key not in received
                    received.add(key)
                elif v != panel["sink"]:
                    assert key not in sent
                    sent.add(key)
                degree[key] += 0
                if prev is not None and (key, old-recv) not in links[prev]:
                    # A receipt occurs d after its issue. Eliminate both receipt dates.
                    links[prev].add((key, old-recv))
                    degree[key] += 1
                prev, old = key, recv
        if maps is not None:
            maps[arm] = pairs
        assert received == sent
        assert len(sent) == 37463
        # Confirm the flight inequalities from the actual directed ordinals.
        def at(key, recv):
            return positions[key, recv]

        positions = {value: event[1] for event, value in pairs.items()}
        assert len(positions) == len(pairs)
        for j in range(74):
            req = (7, 16, j+1, "")
            ans = (16, 7, j+1, "")
            assert at(req, 0) == 2+6*j
            assert at(req, 1) < at(ans, 0)
            if j < 73:
                assert at(ans, 1) == 6+6*j
        for j in range(88):
            assert at((16, 7, j+1, ""), 0) == 2+(arm == "early")+6*j
        word = bytes.fromhex(panel["arms"][arm]["words"]["16"])
        for j, start, stop, early, late in [
                (0, 2, 6, [3, 5, 2], [3, 2]),
                (1, 8, 12, [3, 4, 5, 1, 2], [3, 4, 5, 1, 2]),
                (113, 668, 671, [3, 4, 1, 2], [3, 4, 5, 1, 2])]:
            req = (7, 16, j+1, "")
            ans = (16, 7, j+1, "")
            assert at(req, 0) == start and at(ans, 1) == stop
            assert word[at(req, 1)-1:at(ans, 0)] == bytes(early if arm == "early" else late)
    order = [x for x in degree if not degree[x]]
    for x in order:
        for y, _ in links[x]:
            degree[y] -= 1
            if not degree[y]:
                order.append(y)
    assert len(order) == len(degree)
    return order, links


def dates(order, links, p, q, h, d, strict):
    pins = {(7, 16, j+1, ""): p*j for j in range(74)}
    pins.update({(16, 7, j+1, ""): q*j+d+h for j in range(88)})
    unit = len(order)+1
    times = {}
    for x in order:
        lower = times.get(x, -unit*(1+d*unit))
        if x in pins:
            if pins[x]*unit < lower:
                return False
            times[x] = pins[x]*unit
        else:
            times[x] = lower
        for y, delta in links[x]:
            bound = times[x]+delta*d*unit+int(strict)
            times[y] = max(times.get(y, bound), bound)
    assert all(times[x] == unit*t for x, t in pins.items())
    assert all(times[y]-times[x] >= delta*d*unit+int(strict)
               for x in order for y, delta in links[x])
    return True


def check():
    data = R["load"]("books.json.gz", R["DIGEST"])
    for key in sorted(set(data)-{R["CHANGED"]}):
        order, links = paired(data[key])
        for p, q, h, d, strict in (
                (1, 1, 0, 0, False), (1, 1, 1, 0, False), (73, 72, 73, 0, False),
                (72, 73, 0, 0, False), (2, 2, 0, 1, False),
                (12, 12, 4, 2, True), (12, 12, 2, 3, True), (10000, 9980, 9984, 3, True)):
            assert dates(order, links, p, q, h, d, strict)
        assert len(order) == 37678
        # Above the one-turn threshold a full turn cannot fit.
        assert not dates(order, links, 148, 146, 146, 1, True)
    return len(data)-1, 37678


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
