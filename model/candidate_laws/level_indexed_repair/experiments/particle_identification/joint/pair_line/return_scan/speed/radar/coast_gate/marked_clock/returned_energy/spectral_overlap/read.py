"""Compare physical contact words and compute positive-spectral overlap controls."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = next(p for p in HERE.parents if p.name == "particle_identification")
RING = PI / "photon/static_response"
COAST = run_path(str(HERE.parent / "read.py"))
STATIC = run_path(str(RING / "read.py"))
PAID = run_path(str(RING / "mass_support/paid_modes/read.py"))
load = COAST["read_file"]
E, G, H, S, W = 32674310, 32674305, 32676864, 32670721, 32670726
ROUTE = (*COAST["COAST"], S)
assert ROUTE[-6:] == (E, G, H, S, W, S)


def coast():
    old = load(HERE.parents[1] / "books.json.gz")
    data = load(HERE.parent / "coasts.json.gz")
    for sense in (-1, 1):
        for mode, mark in (("mirror", 3), ("direct", 1)):
            row = data[f"{sense}/{mode}"]
            COAST["check_cut"](mode, sense, row, old)
            arms = row["arms"]
            original, sub = arms["quiet-single"], arms["quiet-local"]
            assert (original["escrow"], original["external"]) == (1, [0, 0])
            assert (sub["escrow"], sub["external"]) == (0, [1, 0])
            assert (
                original["words"] == sub["words"] and original["chart"] == sub["chart"]
            )
            for i, arm in (("quiet-single", original), ("quiet-local", sub)):
                _, _, seen, _ = COAST["inspect"](i, arm)
                assert arm["retired"] == [["W-job", W, S, mark]]
                assert seen == Counter((a, b, mark) for a, b in zip(ROUTE, ROUTE[1:]))
                for u in set(ROUTE):
                    # Each end independently retains the order of payments on its own book.
                    events = [
                        (False, a) if v == u else (True, v)
                        for a, v in zip(ROUTE, ROUTE[1:])
                        if u in (a, v)
                    ]
                    got = []
                    for word in bytes.fromhex(arm["words"][str(u)]):
                        k, t = word % 8, word // 8
                        assert k < 6 and t == mark
                        got.append((k < 3, arm["chart"][str(u)][k // 3][k % 3]))
                    assert got == events
            assert arms["quiet-park"]["words"] == {}
    return original["chart"]


def contains(path, part):
    return any(
        path[i : i + len(part)] == part for i in range(len(path) - len(part) + 1)
    )


def ring(optical_chart):
    data = load(RING / "books.json.gz")
    paths, _, _ = STATIC["read_records"](data, STATIC["MOUNTS"])
    sites = data["sites"]
    assert tuple(sites[i] for i in (10, 4, 5, 0, 6)) == (E, G, H, S, W)
    for u in (E, G, H, S, W):
        assert data["chart"][str(u)][0] == optical_chart[str(u)][0]
    assert data["chart"][str(S)][1] != optical_chart[str(S)][1]
    assert data["chart"][str(W)][1] == optical_chart[str(W)][1]
    counts = {}
    for mount in STATIC["MOUNTS"]:
        all_runs = [p for j in range(6) for p in paths[f"{mount}/{j}"]]
        counts[mount] = tuple(
            sum(contains(p, part) for p in all_runs)
            for part in ((4, 5, 0, 6), (4, 5, 0, 6, 0), (10, 4, 5))
        )
        # If E ever pays G, the sole operating grant must just have reached E
        # from G (other E neighbours hold funds). The next G door faces site 3.
        for p in all_runs:
            for i in range(len(p) - 2):
                if p[i : i + 2] == (10, 4):
                    assert i > 0 and p[i - 1] == 4 and p[i + 2] == 3
    assert data["chart"][str(G)][0] == [H, E, sites[3]]
    assert counts == {"near": (4, 0, 0), "far": (125, 45, 0), "one": (60, 19, 0)}
    steady = load(RING / "mass_support/paid_modes/books.json.gz")
    a = PAID["read"](steady, False)
    assert a == PAID["read"](steady, True)
    for i, x in enumerate((2, 4, 5), 1):
        plus, minus = [a[f"0/{i}/{s}"][0] for s in (1, -1)]
        assert F(plus - minus, 80) == F(1, x)
    return counts


def gram_controls():
    # Positive Hermitian two-port residues as (AA, BB, Re AB, Im AB).
    # Unit AA at t=0 matches every measured static gain in every example.
    def measure(blocks, x):
        g = [F(0)] * 4
        for t, (a, b, u, v) in blocks.items():
            assert t >= 0 and min(a, b) >= 0 and a * b >= u * u + v * v
            for j, y in enumerate((a, b, u, v)):
                g[j] += F(y, x + t)
        return tuple(g)

    a = {0: (1, 1, 1, 0)}
    b = {0: (1, 0, 0, 0), 2: (0, 2, 0, 0)}
    pure = {0: (1, 1, F(3, 10), F(2, 5))}
    mixed = {0: (1, F(1, 4), F(3, 10), F(2, 5)), 2: (0, F(3, 2), 0, 0)}
    for blocks in (a, b, pure, mixed):
        assert all(measure(blocks, x)[0] == F(1, x) for x in (2, 4, 5))
        aa, bb, u, v = measure(blocks, 2)
        assert aa == bb == F(1, 2)
        massive = sum(F(block[1], 2 + t) for t, block in blocks.items() if t > 0) / bb
        ratio = (u * u + v * v) / (aa * bb)
        assert massive <= 1 - ratio
        if blocks in (b, mixed):
            assert massive == 1 - ratio
    assert measure(a, 2)[2:] == (F(1, 2), 0) and measure(b, 2)[2:] == (0, 0)
    assert (
        measure(pure, 2) == measure(mixed, 2) == (F(1, 2), F(1, 2), F(3, 20), F(1, 5))
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Matching (G-H-S-W, G-H-S-W-S, E-G-H) flights:", ring(coast()))
    gram_controls()
    print(
        "Positive Gram models checked; at squared overlap 1/4 both 0 and 3/4 massive response are possible."
    )
