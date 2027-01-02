"""Check the equal-edge construction and replay by local delays only."""

from functools import cache
from gzip import decompress
from hashlib import sha256
from heapq import heappush, heappop
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import Settlement  # noqa: E402
from opening import prepare, _geometry  # noqa: E402
from screen import FACES  # noqa: E402


@cache
def corners(n, i):
    # Twelve integer barycentric numerators in base 2**203, denominator 2**n.
    if not n:
        return tuple(1 << (203 * j) for j in FACES[i])
    a, b, c = corners(n - 1, i // 4)
    x, y, z = a + b, b + c, c + a
    return ((2 * a, x, z), (2 * b, y, x), (2 * c, z, y), (x, y, z))[i % 4]


def check_edges(n):
    names, near = _geometry(n)
    assert len(names) == len(set(names))
    sides = {}
    for i, name in enumerate(names):
        a, b, c = corners(n, name)
        for d, pair in enumerate(((a, b), (b, c), (c, a))):
            assert pair not in sides
            sides[pair] = i, d
    for (a, b), (i, d) in sides.items():
        assert near[i, d] == sides.get((b, a), (len(names),))[0]
    print("Level", n, "homes", len(names), "exact side check passed")


def run(links, slots, stock, hand, bits, lane, reverse, wrong=False):
    """One release to clearance. Only appointments (-1) and arrivals enter the heap."""
    rank = sorted(links, reverse=reverse ^ wrong)
    spacing = 4 * (10**9 + 1)
    unit = 4 * (len(rank) + 1) * spacing
    offset = {u: spacing * (r + 1) for r, u in enumerate(rank)}
    words = {u: bytearray() for u in links}
    last = dict.fromkeys(links, -1)
    queue, booked = [], set()

    def wake(u, date):
        if u not in booked:
            heappush(queue, (date, u, -1, 0))
            booked.add(u)

    for u in links:
        if stock[u] > 1:
            wake(u, 2 * unit * (u % 2 != lane))
    while queue:
        t, u, sender, mask = heappop(queue)
        assert t > last[u]
        if sender >= 0:
            words[u].append(8 * mask + 3 + slots[u].index(sender))
            last[u] = t
            stock[u] += 1
            bits[u] |= mask
            if stock[u] > 1:
                wake(u, t + unit - offset[sender])
            continue
        booked.remove(u)
        lane = 1 - u % 2
        assert stock[u] > 1
        for j in range(min(3, stock[u] - 1)):
            issue = t + offset[u] + j
            assert issue > last[u]
            last[u] = issue
            d = hand[u]
            v = links[u][d]
            words[u].append(8 * bits[u] + d)
            hand[u] = (d + 1) % 3
            stock[u] -= 1
            if v in links:
                heappush(queue, (issue + unit, v, u, bits[u]))
        if stock[u] > 1:
            wake(u, t + 4 * unit)
    assert all(0 <= stock[u] <= 1 for u in links)
    return {u: w.hex() for u, w in words.items()}, lane


def full(n, reverse):
    a = prepare(n, reverse_priority=reverse)
    workers = [u for u in range(a.sink) if a.active[u]]
    links = {u: a.near[u].tolist() for u in workers}
    slots = {u: a.priority[u].tolist() for u in workers}
    inputs = a.stock.tolist(), a.hand.tolist(), a.mask.tolist()
    words, lane = run(links, slots, *inputs, 0, reverse)
    b = Settlement(a).advance()
    assert all(words[u] == b.words(u).tobytes().hex() for u in workers)
    assert lane == b.progress[0] % 2
    print("Full", n, "priority reversed", reverse, "matched entries", len(b.tape))


def aperture():
    h = run_path(str(HERE / "headline.py"))
    spec, sites, links = h["SPEC"], h["U"], h["PORT"]
    raw = decompress((HERE / "words.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == h["DIGEST"]
    a = prepare(202)
    for u in sites:
        assert links[u] == tuple(v if v in sites else 42 for v in a.near[u])
    rows = json.loads(raw)
    assert len(rows) == 204
    for reverse, j, marked, arm, expected in rows:
        slots = h["peers"](reverse)
        hand = dict(zip(sites, spec["preparation"]["initial_hands"], strict=True))
        if j:
            u = sites[(j - 1) // 2]
            hand[u] = (hand[u] + (j - 1) % 2 + 1) % 3
        bits = dict.fromkeys(sites, 0)
        if marked:
            bits.update({19: 1, 40: 2})
        lane = 0
        stock = dict.fromkeys(sites, 1)
        for k, u in enumerate(spec["purchases"].get(arm, [None] * 6)):
            if u is None:
                stock[10] += 52
                stock[3] += 52
            else:
                stock[u] += 104
            if (reverse, j, marked, arm, k) == (False, 0, False, "A", 0):
                bad, _ = run(
                    links,
                    slots,
                    stock.copy(),
                    hand.copy(),
                    bits.copy(),
                    lane,
                    reverse,
                    wrong=True,
                )
                changed = [
                    v for v, w in zip(sites, expected[k], strict=True) if bad[v] != w
                ]
                assert changed == [8, 38, 23, 10, 3]
                print("Reversing timing rank at fixed slots breaks books at", changed)
            words, lane = run(links, slots, stock, hand, bits, lane, reverse)
            assert [words[v] for v in sites] == expected[k]
    print("Aperture 1486 matched", len(rows), "runs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for n in [*range(6), 202]:
        check_edges(n)
    for n in (0, 1):
        for reverse in (False, True):
            full(n, reverse)
    aperture()
