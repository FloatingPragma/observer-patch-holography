"""One possible return at the next meeting of the same two observers."""

from dataclasses import dataclass
import math

import numpy as np
from scipy.special import erfc

from ....chime import sphere
from ....unison_loom import reader

PRICES = {"return": 0.0, "test": 0.25}
TRANSFER = tuple((2, 341002 + 1000 * j) for j in range(4))
BOOKINGS = tuple((l, 321000 + 1000 * j + l) for l in (1, 2) for j in range(4))


def replay(loads, schedule, lo, hi, previous, price):
    """Make every decision from reports and the preceding local word."""
    codes = np.empty((len(loads), 3), dtype=np.uint8)
    for batch in schedule:
        for e, i, j, u, v in zip(*batch, strict=True):
            a, b = int(loads[i]), int(loads[j])
            if a != b:
                s = 1 if a < b else -1
                kind = -1 if abs(a - b) == 2 else 0
            elif a == 1 and previous is not None:
                s = {22: -1, 58: 1}.get(previous[e], 0)
                kind = 1
            else:
                s = kind = 0
            x, y = a, b
            if s:
                low, high = float(lo[e]), float(hi[e])
                proposal = math.erfc(s * (low - high) / math.sqrt(24))
                cost = (s * (low + high) + 2) / 6 + 2 * price * kind
                if proposal < math.exp(-max(0.0, cost)):
                    x += s
                    y -= s
            codes[i, u] = 27 * a + 9 * b + 3 * x + y
            codes[j, v] = 27 * b + 9 * a + 3 * y + x
            loads[i], loads[j] = x, y
    return codes


def contacts(info):
    """Before and after loads at the lower end in the meters' edge order."""
    m = reader.layout(info)
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    left = words[m.pair[:, 0], :, m.slot[:, 0]].T
    right = words[m.pair[:, 1], :, m.slot[:, 1]].T
    a, b, x, y = (left // k % 3 for k in (27, 9, 3, 1))
    if not np.array_equal(right, 27 * b + 9 * a + 3 * y + x):
        raise ValueError("Disagreeing witnesses")
    loss = abs(a - b) == 2
    previous = np.zeros_like(a)
    previous[1:] = np.where(loss[:-1] & (x[:-1] == 1), a[:-1] - 1, 0)
    eligible = (a == 1) & (b == 1) & (previous != 0)
    sign = np.where(eligible, previous, np.sign(b - a))
    kind = eligible.astype(int) - loss.astype(int)
    return sign, kind, x - a, previous


@dataclass(frozen=True)
class Reaction:
    price: float

    def __post_init__(self):
        if self.price not in PRICES.values():
            raise ValueError("Unknown instrument")

    def step(self, order, visits, layers, loads, check, lo, hi, previous, collider):
        if collider is None:
            codes = replay(loads, layers[0], lo, hi, previous, self.price)
        else:
            # Convert each reported contrast to its direction and tail rank.
            # The Collider extension selects the offer on live entering loads.
            surprise = erfc(abs(lo - hi) / math.sqrt(24))
            codes = collider(order, visits, loads, np.column_stack((lo, hi, surprise)))
        reverse = replay(check, layers[1], lo, hi, previous, self.price)
        if not np.array_equal(reverse, codes) or not np.array_equal(check, loads):
            raise ValueError("Reaction order dependence")
        return codes

    def certify(self, info):
        """Check the changed output support, both histories and first consent."""
        faces, ballots = info["faces"], info["ballots"]
        n, t = len(faces), info["passes"]
        peers = sphere.adjacency(faces)
        if (
            faces != sphere.sphere(info["level"]).tolist()
            or sorted(ballots) != list(range(n))
            or peers != info["neighbors"]
            or info["partners"]
            != [sorted(p, key=ballots.__getitem__, reverse=True) for p in peers]
        ):
            raise ValueError("Wrong addresses or priorities")
        codes = sphere._codes(info)
        if (
            codes.shape != (n, 3 * t)
            or info["comparisons_per_observer"] != 3 * t
            or np.any(codes > 80)
        ):
            raise ValueError("Invalid history")
        a, b, x, y = (codes // k % 3 for k in (27, 9, 3, 1))
        loads = np.column_stack((info["initial_loads"], x))
        if (
            not np.isin(loads, [0, 1, 2]).all()
            or not np.array_equal(a, loads[:, :-1])
            or not np.array_equal(loads[:, -1], info["final_loads"])
            or np.any(a + b != x + y)
        ):
            raise ValueError("Broken local load history")
        ends = loads[:, ::3]
        flags = (ends == 0).any(axis=0).astype(int) + 2 * (ends == 2).any(axis=0)
        if (
            flags.tolist() != info["stop_flags"]
            or flags[-1] == 3
            or np.any(flags[:-1] != 3)
        ):
            raise ValueError("Invalid stopping pass")
        s, h, f, _ = contacts(info)
        if np.any((f != 0) & (f != s)):
            raise ValueError("Unlicensed transfer")
        lost = int(np.sum((h == -1) & (f != 0)))
        created = int(np.sum((h == 1) & (f != 0)))
        if lost - created != min(np.sum(loads[:, 0] == 0), np.sum(loads[:, 0] == 2)):
            raise ValueError("Pair count")
        info.update(strict_repairs=lost, created_pairs=created, pair_price=self.price)

    def verify_choices(self, info, tape):
        s, h, f, _ = contacts(info)
        lo, hi = tape["lo"], tape["hi"]
        test = erfc(s * (lo - hi) / math.sqrt(24))
        threshold = np.exp(
            -np.maximum(0, (1 + s * (lo + hi) / 2) / 3 + 2 * h * self.price)
        )
        use = s != 0
        if not np.isfinite(test + threshold).all() or np.any(
            abs(test - threshold)[use] < 1e-11
        ):
            raise ArithmeticError("Unresolved comparison")
        if not np.array_equal(f, np.where(test < threshold, s, 0)):
            raise ValueError("Wrong reaction choice")
