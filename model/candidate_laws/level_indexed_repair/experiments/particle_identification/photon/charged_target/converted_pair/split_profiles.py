"""Exact dark rates for spatially resolved thirds, and what the paid bin counters test."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROFILES = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0))


def prediction(counts):
    return tuple(
        F(3, 4)
        if sum(a * n for a, n in zip(profile, counts, strict=True)) % 3
        else F(0)
        for profile in PROFILES
    )


def recover(dark):
    split = F(4, 9) * sum(dark)
    return (1 - split, *(split - F(4, 3) * p for p in dark))


def native_residues():
    bins = run_path(str(HERE / "catch_bins_read.py"))
    archive = bins["load"](HERE / "catch_bins.json.gz")
    _, tests = bins["verify"](archive)
    meter = run_path(str(HERE.parents[2] / "charge/read.py"))
    q, offsets = meter["calibrate"](bins["load"](meter["HERE"] / "books.json.gz"))
    X, N, ports = bins["X"], bins["N"], bins["BINS"]
    workers = (X, *ports)
    assert [q.get(u, 0) for u in workers] == [0, 0, 2, 1]

    def changes(row):
        book = []
        for name in ("before", "after"):
            panel = bins["priced"](row[name], workers)
            book.append(
                {
                    u: q.get(u, 0) * n + offsets.get(u, (0, 0, 0))[k]
                    for u, (n, k) in panel.items()
                }
            )
        return tuple((book[1][u] - book[0][u]) % 3 for u in workers)

    for turn, case, side, dose in product(
        (-1, 1), ("flight", "last"), range(3), (1, 2, 3)
    ):
        caught, missed = [f"{turn}/{case}/{d}/{side}/{dose}" for d in (X, N)]
        h, k = tests[caught], tests[missed]
        excess = tuple(a - b for a, b in zip(h, k, strict=True))
        last = (side + dose - 1) % 3
        assert excess == tuple(int(j == last) for j in range(3))
        a, b = (changes(archive["tests"][key]) for key in (caught, missed))
        net = tuple((u - v) % 3 for u, v in zip(a, b, strict=True))
        assert net[1:] == tuple(
            q.get(v, 0) * c % 3 for v, c in zip(ports, excess, strict=True)
        )
        assert sum(net) % 3 == 0
        if dose == 3:
            assert a == (0, 0, 2, 1) and h == (1, 1, 1)
            assert prediction(a[1:]) == (0, F(3, 4), F(3, 4), F(3, 4))
            assert prediction(h) == (F(3, 4), F(3, 4), F(3, 4), 0)


def verify():
    native_residues()
    obs = run_path(str(HERE / "catch_bins_read.py"))["observations"]()
    assert obs == tuple(n for n in product(range(4), repeat=3) if sum(n) == 3)
    signatures = set()
    for n in obs:
        split = max(n) < 3
        w = (int(not split), *(int(split and k == 0) for k in n), int(n == (1, 1, 1)))
        dark = prediction(n)
        assert recover(dark) == w
        assert (dark[0] + dark[1] == 0) == (not split)
        # Optional inclusive linear-current measurement. Sum over *complete*
        # final outcomes at each individual bin, normalize to the uniform drive.
        strength = F(sum(k * k for k in n), 9)
        assert strength in (F(1), F(5, 9), F(1, 3))
        assert 8 * sum(dark[:3]) == 27 * (1 - strength)
        signatures.add(dark)
    assert len(signatures) == 5
    # For each omitted profile the other three give identical probabilities
    # on two mixtures with different fractions of separated charge.
    zero = (F(0),) * 4
    for i in range(4):
        blind = next(p for p in signatures if p != zero and p[i] == 0)
        others = signatures - {zero, blind}
        first = tuple(F(2, 3) * p for p in blind)
        second = tuple(sum(p[j] for p in others) / 3 for j in range(4))
        assert first[i] != second[i] and all(
            first[j] == second[j] for j in range(4) if j != i
        )
        assert (recover(first)[0], recover(second)[0]) == (F(1, 3), 0)
    print(
        "A single whole unit is dark-port silent on all profiles. Two nulls exclude a split into thirds across these three regions."
    )
    print(
        "Four rates recover co-location, the three possible empty bins and the one-in-each-bin share, including on arbitrary mixtures."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
