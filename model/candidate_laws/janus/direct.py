"""Evaluate fixed Janus comparisons without scheduling repairs. Check delivered books."""

from itertools import accumulate
from operator import mul

from . import network
from .law import Page, opening, run


def factors(entry):
    """Local data computable in parallel before any comparison has returned."""
    p, slots = entry
    base = (p,) + tuple(q for q, _ in slots[:-1])
    return tuple(
        (q, network.side(q, u), network.side(b, u) * network.side(q, u))
        for b, (q, u) in zip(base, slots, strict=True)
    )


def solve(data):
    """Prefix products give all authored replies from the local data."""
    products = accumulate((c for _, _, c in data), mul)
    return tuple(
        Page(w * y, q, y, w) for (q, y, _), w in zip(data, products, strict=True)
    )


def recover(pages):
    """Inverse on public data, using the ordered pages held in a seal."""
    previous = 1
    out = []
    for x, q, y, w in pages:
        if x not in (-1, 1) or y not in (-1, 1) or w != x * y or q not in network.ports:
            raise ValueError("Invalid signed page")
        out.append((q, y, previous * w))
        previous = w
    return tuple(out)


def direct_seals(start, near):
    own = [solve(factors(entry)) for entry in start]
    return {
        h: (own[h], tuple(own[j][: near[j].index(h) + 1] for j in contacts))
        for h, contacts in enumerate(near)
    }


def controls():
    # Both tapes return (x,y)=(+,+) to every question against the opening.
    a = (0, ((1, 0), (0, 0), (0, 0)))
    b = (0, ((1, 0), (0, 10), (0, 0)))
    for p, slots in (a, b):
        assert all(network.side(p, u) == network.side(q, u) == 1 for q, u in slots)
    initial = opening(20, 321)

    def delivered(entry):
        _, logs, _, _ = run(0, (entry, *initial[1:]))
        return logs[19][-1][0][0]

    left, right = delivered(a), delivered(b)
    assert tuple(page.w for page in left) == (1, 1, 1)
    assert tuple(page.w for page in right) == (1, -1, -1)
    assert (left, right) == (solve(factors(a)), solve(factors(b)))
    # Antipodal first pole flips both reports, leaving every decision unchanged.
    swapped = delivered((0, ((1, 3), *a[1][1:])))
    assert tuple(page.w for page in swapped) == tuple(page.w for page in left)
    assert swapped[0] == Page(-1, 1, -1, 1) and swapped[1:] == left[1:]
    return left, right, swapped


def audit(level, seed):
    near = network.levels()[level][0].across.tolist()
    start = opening(len(near), seed)
    direct = direct_seals(start, near)
    for h, (own, _) in direct.items():
        assert recover(own) == factors(start[h])
    _, logs, _, _ = run(level, start)
    assert all(log[-1] == direct for log in logs)
    disagreements = sum(page.w < 0 for own, _ in direct.values() for page in own)
    return len(near), disagreements


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable consistency checks")
    for level, seed in ((0, 321), (0, 881), (1, 321), (1, 881), (1, 20261224)):
        n, count = audit(level, seed)
        print(
            f"{n} homes, seed {seed}: {count}/{3 * n} disagreements. All final books match."
        )
    for pages in controls():
        print("Observer 19 at v9 reads home 0:", pages)
