"""A lower bound on the complete Level 202 sphere, with physical addresses."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "lock.py"))
PEERS = run_path(str(HERE.parents[7] / "particle_identification/sphere202.py"))["peers"]


def collar(core, radius):
    def working(h):
        return h // 2 % 257 != 139

    assert all(working(h) for h in core)
    seen = frontier = set(core)
    for _ in range(radius):
        frontier = {w for h in frontier for w in PEERS(h) if working(w)} - seen
        seen = seen | frontier
    return {h: PEERS(h) for h in sorted(seen)}


def check():
    x = 0
    z = PEERS(x)[0]
    y = PEERS(z)[1]
    p, q = PEERS(x)[2], PEERS(y)[1]
    core = (x, y, z, p, q)
    assert y == 2**405 + 6 and len(set(core)) == 5
    assert z in PEERS(y) and z < p and z < q
    assert p == max(PEERS(x)) and q == max(PEERS(y))
    print("Physical addresses", core)
    for radius, count, four, six in ((32, 2682, 246, 656), (64, 10456, 410, 1088)):
        chart = collar(core, radius)
        assert len(chart) == count
        for stock, n in ((4, four), (6, six)):
            guarantee = READER["guarantee"](chart, core, stock, n+1)
            assert guarantee == n
            print(radius, stock, guarantee, READER["period"](n, 1))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
