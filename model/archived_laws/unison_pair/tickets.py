"""Neutral binary comparisons. No duration, momentum or mass input."""

from collections import Counter
from dataclasses import dataclass
from itertools import chain
import numpy as np


def require(ok, why):
    if not ok:
        raise ValueError(why)


@dataclass
class ListPair:
    right: np.ndarray
    left: np.ndarray
    plus_minus: np.ndarray
    minus_plus: np.ndarray

    def __post_init__(self):
        a, b = len(self.right), len(self.left)
        require([z.shape for z in self.blocks()] == [(a, a), (b, b), (a, b), (b, a)], "shape")

    def blocks(self):
        return [self.right, self.left, self.plus_minus, self.minus_plus]


class Store:
    def __init__(self):
        self.cursor = 0

    def take(self, n):
        require(n >= 0, "negative quantity")
        out = np.arange(self.cursor, self.cursor + n)
        self.cursor += n
        return out

    def prepare(self, a, b):
        # One distinct comparison for each ordered pair of list entries.
        require(a >= 0 and b >= 0 and a + b > 0, "empty list")
        square = self.take((a + b) ** 2).reshape(a + b, a + b)
        return ListPair(square[:a, :a], square[a:, a:], square[:a, a:], square[a:, :a])


def merge(x, y, beam):
    a, b = len(x.right), len(x.left)
    require(a == len(y.right) and b == len(y.left) and len(beam) == 2 * a * a, "input")
    u, v = beam.reshape(2, a, a)
    joined = ListPair(
        np.block([[x.right, u], [v, y.right]]),
        x.left,
        np.vstack((x.plus_minus, y.plus_minus)),
        np.hstack((x.minus_plus, y.minus_plus)),
    )
    return joined, y.left.ravel()


def split(z, beam):
    n, b = len(z.right), len(z.left)
    require(n % 2 == 0 and len(beam) == b * b, "split")
    a = n // 2
    x = ListPair(z.right[:a, :a], z.left, z.plus_minus[:a], z.minus_plus[:, :a])
    y = ListPair(z.right[a:, a:], beam.reshape(b, b), z.plus_minus[a:], z.minus_plus[:, a:])
    return x, y, np.r_[z.right[:a, a:].ravel(), z.right[a:, :a].ravel()]


def strike(packet, beam):
    """Continue while a whole layer of joins is funded. Return surplus untouched."""
    returned = []
    while len(packet) >= 2 and len(packet) % 2 == 0:
        k = 2 * len(packet[0].right) ** 2
        if not k or len(beam) < len(packet) // 2 * k:
            break
        new = []
        for x, y in zip(packet[::2], packet[1::2], strict=True):
            z, back = merge(x, y, beam[:k])
            new.append(z)
            returned.extend(back.tolist())
            beam = beam[k:]
        packet = new
    return packet, np.array(returned, dtype=int), beam


def bounce(packet, beam):
    """Replace the surplus positive square by an opposing beam at the splitter."""
    outgoing = []
    new = []
    for z in packet:
        a, b = len(z.right), len(z.left)
        require(a >= b and len(beam) >= a * a - b * b, "mirror")
        outgoing.extend(z.right.ravel()[b * b :].tolist())
        right = z.right.ravel()[: b * b].reshape(b, b)
        left = np.r_[z.left.ravel(), beam[: a * a - b * b]].reshape(a, a)
        beam = beam[a * a - b * b :]
        new.append(ListPair(right, left, z.minus_plus, z.plus_minus))
    return new, np.array(outgoing, dtype=int), beam


def ports(packet):
    return [np.concatenate([z.blocks()[j].ravel() for z in packet]) for j in range(4)]


def inventory(packet, *beams):
    return Counter(chain.from_iterable((ports(packet) if packet else []) + list(beams)))


def spread(n, k, order):
    """A local accumulator emits k marks in n advances. No measured velocity."""
    require(0 <= k <= n and n > 0, "accumulator")
    carry = 0
    for i in range(n):
        if order == "first":
            yield int(i < k)
        else:
            mark, carry = divmod(carry + k, n)
            yield mark


def itinerary(packet, order="even", clock="mixed"):
    # Tie one plus to one minus. The two appointments remain, both at rest.
    plus, minus, pm, mp = ports(packet)
    require(len(plus) + len(minus) > 0, "no agreement")
    paired = min(len(plus), len(minus))
    turns = np.r_[pm, mp]
    work = np.r_[plus, minus]
    require(clock in ("mixed", "all") and order in ("even", "first"), "choice")
    count = len(work)
    free = plus[paired:] if len(plus) >= len(minus) else minus[paired:]
    idle = np.r_[plus[:paired], minus[:paired]]
    active = iter(free)
    waiting = iter(idle)
    marks = iter(turns if clock == "mixed" else work)
    path = []
    for go, tick in zip(
        spread(count, len(free), order),
        spread(count, len(turns) if clock == "mixed" else count, order),
        strict=True,
    ):
        direction = (1 if len(plus) > len(minus) else -1) if go else 0
        path.append((direction, next(active if go else waiting), next(marks) if tick else None))
    require(Counter(row[1] for row in path) == Counter(work), "fare")
    if clock == "mixed":
        require(
            Counter(row[2] for row in path if row[2] is not None) == Counter(turns),
            "clock inventory",
        )
    return path
