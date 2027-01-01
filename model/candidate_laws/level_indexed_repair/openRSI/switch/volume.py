"""Exact local controls for the lattice clock. No finite-box spectrum is used."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

B = run_path(str(Path(__file__).with_name("branch.py")))
diagonal = B["diagonal"]
OFFSETS = (Q(4), Q(2), Q(1, 5), Q(1), Q(7, 4))


def weight(v, w):
    """Multiply each amplitude by sqrt(abs(site)) to keep all entries rational."""
    assert abs(v - w) == 4
    return abs(v) * abs((v + w) / 2)


def recur(offset):
    # Cauchy data a_v = sqrt(|v|) f_v at t=0. Compute even jets by applying -K.
    first = 0 if offset in (4, 2) else -6
    sites = [offset + 4 * i for i in range(first, 8)]
    a = {v: Q((5 * i + 3) % 13 - 6, i + 2) for i, v in enumerate(sites)}
    jets = [a]
    for _ in range(len(sites)):
        prev = jets[-1]
        cur = {}
        for v in prev.keys() | {s + k for s in prev for k in (-4, 4)}:
            if v == 0 or (first == 0 and v < offset):
                continue
            cur[v] = -diagonal(v) * prev.get(v, 0) + sum(
                weight(v, w) * prev.get(w, 0) for w in (v - 4, v + 4)
            )
        jets.append(cur)
    # Reconstruct from local data alone. The missing row past a broken edge
    # contributes zero, not a second independently chosen initial value.
    near = [offset] if first == 0 else [offset - 4, offset]
    known = {v: [jet[v] for jet in jets] for v in near}
    while len(known) < len(sites):
        for step in (-4, 4):
            v = min(known) if step < 0 else max(known)
            w = v + step
            if w not in sites:
                continue
            inward = v - step
            if inward not in known:
                assert inward == 0 or weight(v, inward) == 0
            here = known[v]
            other = known.get(inward, [0] * len(here))
            known[w] = [
                (here[k + 1] + diagonal(v) * here[k] - weight(v, inward) * other[k])
                / weight(v, w)
                for k in range(len(here) - 1)
            ]
    assert {v: a0[0] for v, a0 in known.items()} == a
    for v in sites:
        assert weight(v, v + 4) * weight(v + 4, v) == B["link_squared"](v)


def transfer(v, lam):
    # Test the determinant and identity, including the inhomogeneous forcing.
    a0, flux = Q(7, 4), Q(-2, 3)
    for r in (Q(0), Q(-1, 3)):
        # r denotes r_v/sqrt(v) in SPECTRUM.md
        new = flux - lam * a0 / v - r
        plus = a0 + new / (v + 2)
        minus = a0 - flux / (v - 2)
        assert (diagonal(v) - lam) * a0 - weight(v, v - 4) * minus - weight(
            v, v + 4
        ) * plus == v * r
        assert plus * new - a0 * flux == new**2 / (v + 2) - lam * a0**2 / v - r * a0
        assert (1 - lam / (v * (v + 2))) + lam / v / (v + 2) == 1
        # Arbitrary three-site multiplier. Check [K,chi] in scaled components.
        lo, mid, hi = Q(2, 3), Q(1, 3), Q(1, 7)
        residual = (
            (diagonal(v) - lam) * a0 * mid
            - weight(v, v - 4) * minus * lo
            - weight(v, v + 4) * plus * hi
        ) / v
        assert (
            residual - r * mid
            == (v - 2) * (mid - lo) * minus + (v + 2) * (mid - hi) * plus
        )


def main():
    for offset in OFFSETS:
        recur(offset)
        for n in range(2, 35):
            for energy in (Q(0), Q(1, 7), Q(4), Q(97, 3)):
                transfer(offset + 4 * n, energy)
    print(
        "Two endpoint and three crossing sectors. Exact even derivatives reconstruct all seeded sites."
    )
    print("660 tail checks, both residuals, flux identity and cutoff commutator.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
