"""Two local readers. No receipt dates, service counters or propagation speed."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("fork.py")))
INNER, OUTER = 4452, 4468
PAYERS = {INNER: (4363, 4455), OUTER: (4427, 4471)}
CALIBRATION = {
    INNER: {(-1, -1, 0), (0, 0, 0), (1, 1, 0), (1, 0, 0)},
    OUTER: {(-1, -1, -2), (-1, 0, -1), (0, 0, 0), (-1, 1, 0), (1, 0, 1), (1, 1, 2)},
}


def read_four(window, payers, priority):
    """Either a return and an issue or both returns in one intake."""
    a, b, first, last = window
    assert (a, b) == (0, 1) and 3 <= first < 6
    name = priority[first - 3]
    assert name in payers
    if last < 3:
        assert last == 2
        return -1 if name == payers[0] else 1
    assert first < last < 6 and {name, priority[last - 3]} == set(payers)
    return 0


def initial(u, i, j, k, opening):
    hands = opening.copy()
    hands[4378] = 1 - i
    hands[4455] = 0 if j < 0 else 2
    hands[4450] = 2 if j > 0 else 0
    hands[4425] = 1 if k < 0 else 2 if k > 0 else 0
    hands[4527] = int(k == -2)
    hands[4514] = 2 * int(k == 2)
    return hands


def serial_paths(u, i, j, k, books, links, opening, setup=initial):
    hands = setup(u, i, j, k, opening)
    stream = {v: iter(words) for v, words in books.items()}
    legs = []
    for payer in PAYERS[u]:
        route = [u]
        while True:
            x = route[-1]
            d = next(stream[x])
            assert d == hands[x]
            hands[x] = (d + 1) % 3
            y = links[x][d]
            assert next(stream[y]) == 3 + sorted(links[y]).index(x)
            route.append(y)
            if y == u:
                break
        assert route[-2] == payer
        legs.append(route)
    assert all(next(it, None) is None for it in stream.values())
    return legs


def verify_cases(rows, links, hand, excluded, reverse, setup=initial, suffix=14):
    trips, scores = {}, {}
    x_by_i, y_by_j, reference = {}, {}, {}
    tail = None
    for (u, i, j, k), serial, one, parallel, two in rows:
        key = (u, i, j, k)
        assert key not in scores
        book, active = F["unpack"](serial), F["unpack"](parallel)
        assert set(excluded).isdisjoint(book.keys() | active.keys())
        p, q = serial_paths(*key, book, links, hand, setup)
        F["compare"](links, [u], p, q, active, reverse)
        if u == INNER:
            assert (len(p)-1, len(q)-1) == (8+2*i, 8+2*j)
            assert x_by_i.setdefault(i, p) == p and y_by_j.setdefault(j, q) == q
            trips[i, j] = p, q
        else:
            assert len(p)-1 == 20+suffix+2*k and reference.setdefault(k, p) == p
            x, y = trips[i, j]
            assert q[4:-suffix] == x + y[1:]
            if tail is None:
                tail = q[:5], q[-suffix-1:]
            assert (q[:5], q[-suffix-1:]) == tail
            assert book[INNER] == bytes([5, 0, 3, 1, 4, 2])
            # The first outer return may interrupt the longer inner menu.
            assert book[INNER].startswith(active[INNER])
            if suffix == 14:
                assert active[INNER] == book[INNER]
        for raw, words in ((one, book[u]), (two, active[u])):
            codes = bytes(8-v if reverse and v >= 3 else v for v in bytes.fromhex(raw))
            assert words == codes[:len(words)] and len(words) in (3, 4)
        scores[key] = read_four(bytes.fromhex(two), PAYERS[u],
                                sorted(links[u], reverse=reverse))
    return scores


def verify_scale(scores):
    """Nine balance equations plus one orientation. No path lengths here."""
    for u, keys in CALIBRATION.items():
        for key in keys:
            assert scores[(u,) + key] == int(u == INNER and key == (1, 0, 0))
    # Matched levels coincide. The two central outer balances force equal
    # steps. Put the middle at zero and the positive step at one.
    x = {-1: -1, 0: 0, 1: 1}
    refs = {}
    for i, j, k in CALIBRATION[OUTER]:
        assert refs.setdefault(k, x[i] + x[j]) == x[i] + x[j]
    counts = Counter()
    for (u, i, j, k), observed in scores.items():
        if (i, j, k) in CALIBRATION[u]:
            continue
        difference = x[i] - x[j] if u == INNER else refs[k] - x[i] - x[j]
        assert observed == (difference > 0) - (difference < 0)
        counts[u, observed] += 1
    return counts


def check():
    links, hand, _, excluded, _ = F["opening"]()
    digest = "779c30aacfa0ddd812444b322d485e47a5a4bb7b839817430740e489db4a1890"
    normal, flipped = F["read"]("nested", digest)
    scores = verify_cases(normal, links, hand, excluded, False)
    assert scores == verify_cases(flipped, links, hand, excluded, True)
    settings = list(product(range(-1, 2), repeat=2))
    assert set(scores) == ({(INNER, i, j, 0) for i, j in settings}
                           | {(OUTER, i, j, k) for i, j in settings for k in range(-2, 3)})
    return verify_scale(scores)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Other readings by observer and sign", check())
