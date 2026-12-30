"""Locality certificate for the unmodified physical sphere, placement one."""

from functools import cache
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
grid = run_path(str(HERE.parents[1] / "particle_identification/levels.py"))
CENTRE = 16330
# First level, common radius, retained radius, certified native prefix.
WINDOWS = [(5, 18, 7, 10), (6, 39, 10, 28), (7, 56, 15, 40)]


@cache
def neighbours(h):
    return tuple(grid["door"](202, 2 * h, k)[0] // 2 for k in range(3))


@cache
def region(origin=CENTRE, radius=60):
    dist = {origin: 0}
    queue = [origin]
    for h in queue:
        if dist[h] < radius:
            for v in neighbours(h):
                if v not in dist:
                    dist[v] = dist[h] + 1
                    queue.append(v)
    return dist


def certificate():
    dist = region()
    assert CENTRE % 257 == 139
    assert min(dist) > 3 and max(dist) < 4**7
    for level, radius, keep, t in WINDOWS:
        domain = {h for h, d in dist.items() if d <= radius}
        assert keep + t < radius
        for ell in range(level, 203):
            assert not (grid["protected"](ell) & domain)
        for h in domain:
            if dist[h] == radius:
                continue
            for k, v in enumerate(neighbours(h)):
                assert v in domain
                w, back = grid["door"](202, 2 * h, k)
                assert w == 2 * v + 1 and neighbours(v)[back] == h
                # With no root table, a cross-root call would raise.
                if level == 7:
                    assert grid["peer"]({}, 7, h, k) == (v, back)
                else:
                    assert grid["door"](level, 2 * h, k) == (w, back)
    assert not (grid["protected"](202) & dist.keys())
    return dist


def contacts(u):
    return tuple(2 * v + 1 - u % 2 if v % 257 != 139 else -1
                 for v in neighbours(u // 2))


def panel(keep):
    return [2 * h + b for h, d in sorted(region().items())
            if d <= keep and h % 257 != 139 for b in (0, 1)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(len(certificate()))
