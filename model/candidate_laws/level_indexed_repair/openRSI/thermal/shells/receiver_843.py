"""Replay the signed one-unit paths and the timing test of RECEIVER_843.md."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "harmonic.py"))
R = H["R"]
DIGEST = "2d2756458b82c92cbca7a0caaf6a4c57965df3463c1a6e91d1f44d775ea04649"
A, B = 381, 2013


def replay(links, first, sink, counts, pulses):
    """Each pulse pays through the one live door until collection."""
    hand = {u: (first[u] + sum(book[:3])) % 3 for u, book in counts.items()}
    paid = Counter()
    assert len(pulses) == 23
    for i, path in enumerate(pulses, 1):
        at = 843
        for u in path:
            assert u == at
            at = links[u][hand[u]]
            paid[u] += 1
            hand[u] = (hand[u] + 1) % 3
        assert at == sink
        if i == 22:
            assert not ({A, B} & set(path))
            previous = (max(paid.values()), paid[A], paid[B])
    ordered = [(i, u, path[i + 1]) for i, u in enumerate(path) if u in (A, B)]
    return ordered, previous, (max(paid.values()), paid[A], paid[B])


def witness(x, y, costs, rate_x, rate_y):
    """Assign all A and B receipts strictly increasing dates in A units."""
    a, b, _, d, e, f = (costs[u] for u in (320, 434, 444, 1872, 2130, 2156))
    assert a < rate_x * d and b > rate_x * (e + f)
    assert rate_y * (e + f) < a
    # X sets B2 to zero. Place A2 inside its feasible open interval.
    end = (max(a, rate_x * (d + e + f) - b) + rate_x * d) / 2
    # Y sets A3 to zero. Center B1..B3 inside the A3..A4 gap.
    for order, rate, start in (
        (x, rate_x, {A: end - a, B: -rate_x * f}),
        (y, rate_y, {A: -b - costs[444], B: (a - rate_y * (e + f)) / 2}),
    ):
        dates = []
        for _, u, v in order:
            dates.append(start[u])
            start[u] += costs[v] * (1 if u == A else rate)
        assert all(t < s for t, s in zip(dates, dates[1:]))


def check():
    run_path(str(HERE / "acquire_843.py"))["forecast"]()
    raw = decompress((HERE / "receiver_843.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    wells = decompress((HERE / "two_wells.json.gz").read_bytes())
    assert sha256(wells).hexdigest() == R["PAIR_SHA"]
    sink, header, _, _ = json.loads(wells)
    links, books, _ = R["pair_data"]()
    hand = {u: h for u, _, _, _, h in header}
    graph, coeff = H["graph"](links), H["coeff"]()
    orders = []
    for k, (donor, pulses) in enumerate(json.loads(raw)):
        assert donor == (732, 2124)[k]
        order, before, after = replay(links, hand, sink, books[k], pulses)
        orders.append(order)
        assert sum(map(len, pulses)) == (13050, 19206)[k]
        assert len(pulses[-1]) == (1694, 1595)[k]
        assert before == ((76, 21, 11), (83, 29, 14))[k]
        assert after == ((81, 26, 16), (94, 35, 17))[k]
        # Check the original contrast. The bound covers every later prefix.
        psi = H["lift"](links, graph, coeff, books[k])
        diff = psi[A] - psi[B]
        assert (331.92 < diff < 331.94) if k == 0 else (-326.49 < diff < -326.47)
        bound = Q(2, 3) * (after[0] + max(after[1:]))
        assert bound <= 86
        print(donor, "contrast", round(diff, 4), "change at most", bound)

    x, y = orders
    assert x == [
        (38, B, 2156),
        (58, B, 1872),
        (102, A, 320),
        (104, A, 434),
        (294, B, 2130),
        (296, B, 2156),
        (330, B, 1872),
        (404, A, 444),
        (406, A, 320),
        (516, A, 434),
    ]
    assert y == [
        (284, A, 434),
        (286, A, 444),
        (288, A, 320),
        (472, B, 2130),
        (484, B, 2156),
        (502, B, 1872),
        (832, A, 434),
        (834, A, 444),
        (836, A, 320),
    ]
    assert all(
        p[-1][i - 1] == 320
        for (_, p), i in zip(json.loads(raw), (104, 832), strict=True)
    )
    witness(
        x, y, {320: 2, 434: 3, 444: 2, 1872: 2, 2130: 1, 2156: 1}, Q(11, 10), Q(9, 10)
    )
    witness(
        x, y, {320: 3, 434: 3, 444: 3, 1872: 4, 2130: 1, 2156: 1}, Q(9, 10), Q(11, 10)
    )
    print("Both rate orientations fit with different phase prices")
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
