"""Calibrate from six receiver windows, then compare the remaining thirty."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("fork.py")))
B = F["B"]
MENU = list(product(range(3), range(2), range(2), range(3)))
ANCHORS = ("1000", "0100", "2001", "1101", "0011", "2102")


def reading(window, priority):
    """Use only the five postings and B's own intake order."""
    receipt, first, second, back, last = window
    assert (receipt, first, second) == (3 + priority.index(5616), 0, 1)
    assert 3 <= back < 6
    payer = priority[back - 3]
    assert payer in (5160, 5526)
    if last < 3:
        assert last == 2
        return -1 if payer == 5160 else 1
    assert 3 <= back < last < 6
    assert {payer, priority[last - 3]} == {5160, 5526}
    return 0


def passive(links, hand, setting, book):
    """Consume both signed ends of the passive pulse through B's third receipt."""
    i, j, k, l = setting
    hand = hand.copy()
    hand.update({5247: (0, 2, 1)[i], 5200: 1-j, 5152: 2*k, 5307: 2-l})
    path = [5298]
    stream = {v: iter(w) for v, w in book.items()}
    for _ in range(3):
        while True:
            u = path[-1]
            door = next(stream[u])
            assert door == hand[u]
            hand[u] = (door + 1) % 3
            v = links[u][door]
            assert next(stream[v]) == 3 + sorted(links[v]).index(u)
            path.append(v)
            if v == B:
                break
    assert all(next(it, None) is None for it in stream.values())
    return F["parts"](path, B)


def difference(setting, residuals):
    """Solve the six anchor equations in units of the 5200 loop."""
    i, j, k, l = setting
    a, b, c, d, e, f = residuals
    x, xx, z = 1+a-b, 1+c-d, 2+a-b-d+e
    base, v, w = 1-b, 1+a-d, 1+c-f
    return (0, x, x+xx)[i] + j + k*z - base - (0, v, v+w)[l]


def sensitivity():
    # Coefficients of each of the six independent calibration errors.
    bounds = {}
    for key in MENU:
        delta = difference(key, [0]*6)
        weights = [difference(key, [int(i == j) for j in range(6)]) - delta
                   for i in range(6)]
        code = "".join(map(str, key))
        if code in ANCHORS:
            assert delta == 0 and weights == [int(a == code) for a in ANCHORS]
        elif delta:
            assert sum(map(abs, weights)) + 1 <= 6 * abs(delta)
        else:
            bounds[code] = sum(map(abs, weights))
    assert bounds == {"0112": 3, "1012": 5}


def insert(route, at, loop):
    index = route.index(at) + 1
    return route[:index] + loop + route[index:]


def check():
    links, hand, sink, excluded, panel = F["opening"]()
    digest = "f44a435d95ee14926d9474f40d6eae58597b36048054ad313df542981e7c95bd"
    rows = F["read"]("balance", digest)
    original = F["LOCAL"]["chain"](F["unpack"](dict(panel)[5298]), 5298, links, hand, sink)
    approach = F["parts"](original, B)[0]
    readings = {}
    short_p = short_q = None
    assert len(rows) == 2
    for rev, cases in enumerate(rows):
        assert [tuple(row[0]) for row in cases] == MENU
        priority = sorted(links[B], reverse=bool(rev))
        for setting, single, fork, raw in cases:
            i, j, k, l = setting
            alone, active = F["unpack"](single), F["unpack"](fork)
            assert not set(excluded).intersection(alone.keys() | active.keys())
            prefix, p, q = passive(links, hand, setting, alone)
            assert prefix == approach
            assert len(p)-1 == 78+2*i+2*j+4*k and len(q)-1 == 80+2*l
            assert (p[-2], q[-2]) == (5160, 5526)
            if short_p is None:
                assert not any(setting)
                short_p, short_q = p, q
            want = insert(short_p, 5247, [5244, 5247, 5240, 5247][4-2*i:])
            if j:
                want = insert(want, 5200, [5577, 5200])
            if k:
                want = insert(want, 5152, [1857, 1952, 1857, 5152])
            assert p == want
            assert q == insert(short_q, 5307, [5300, 5307, 5310, 5307][4-2*l:])
            F["compare"](links, prefix, p, q, active, rev)
            window = bytes.fromhex(raw)
            result = reading(window, priority)
            # Map the actual raw slots to the archive's ascending slot convention.
            codes = bytes(8-v if rev and v >= 3 else v for v in window)
            assert active[B] == (codes if result == 0 else codes[:4])
            key = "".join(map(str, setting))
            if rev:
                assert readings[key] == result
            else:
                readings[key] = result
    assert all(readings[key] == 0 for key in ANCHORS)
    sensitivity()
    score = Counter()
    for key, observed in readings.items():
        if key not in ANCHORS:
            prediction = difference(map(int, key), [0]*6)
            assert observed == (prediction > 0) - (prediction < 0)
            score[observed] += 1
    return score


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Other settings by receiver reading", check())
