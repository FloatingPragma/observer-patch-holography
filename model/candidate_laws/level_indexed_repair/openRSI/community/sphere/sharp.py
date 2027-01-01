"""Small certificates for shortest fixed schedules on two and four given buyers."""

from itertools import islice
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BUY = run_path(str(HERE / "buyers.py"))
REG = BUY["REG"]
SITES = (32, 33, 21, 20)
D, P, ROOT = 6480, 6481, 7


def restrictions(columns, sites, m):
    """Keep one harmonic list representing each restriction to the buyers."""

    def project(q):
        return tuple(q[j] for j in sites)

    zero = (0,) * 38
    lifts = {project(zero): zero}
    for q in columns:
        old = lifts.copy()
        for k in range(1, m):
            if tuple(k * q[j] % m for j in sites) in old:
                break
            for r in old.values():
                b = tuple((x + k * y) % m for x, y in zip(r, q, strict=True))
                lifts[project(b)] = b
    return lifts


def visible(near, sites, shifts, m, q):
    n = lcm(2, m)
    for bit in shifts:
        b = [(x * (n // m) + y * (n // 2)) % n for x, y in zip(q, bit, strict=True)]
        REG["check"](near, b, n)
        assert all(b[j] == q[j] * (n // m) for j in sites)
        for u in (32, 33):
            for d in (1,) if len(sites) == 2 else (1, 0, 2):
                v = near[u][d]
                if b[u] != (b[v] if v < 38 else 0) and BUY["signed"](near, b, u, d, n):
                    return True
    return False


def main():
    assert all(P % i for i in range(2, isqrt(P) + 1))
    assert pow(ROOT, D, P) == 1
    assert all(pow(ROOT, D // p, P) != 1 for p in (2, 3, 5))
    near, _ = REG["R"]["load"]()
    columns = [tuple(int(D * x) for x in row) for row in REG["R"]["inverse"](near)]
    for q in columns:
        REG["check"](near, q, D)
    shifts = list(islice(REG["parity"](near, SITES), 7))
    for sites, expected in ((SITES[:2], (64, 243, 5)), (SITES, (4096, 2187, 25))):
        for m, count in zip((16, 81, 5), expected, strict=True):
            lifts = restrictions(columns, sites, m)
            assert len(lifts) == count
            missing = set(lifts) - {(0,) * len(sites)}
            checks = 0
            for key, q in lifts.items():
                if key not in missing:
                    continue
                assert visible(near, sites, shifts, m, q), (sites, m, key)
                checks += 1
                for k in range(m):
                    if gcd(k, m) == 1:
                        missing.discard(tuple(k * x % m for x in key))
            assert not missing
            print(sites, m, count, checks)
        print("Required length multiple", prod(expected))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
