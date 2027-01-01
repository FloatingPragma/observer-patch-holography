"""Check the example's influence graphs exactly for two triples."""

from fractions import Fraction
from itertools import product


def indices(flags, signs, protected=None):
    # Value 0 marks a failed copy. Reduced dummy index is 2.
    n = len(flags)
    out = [int(bit) for bit in flags]
    for a in range(0, n, 3):
        if all(flags):
            masks = signs if protected is None else protected
            left = masks[(a - 3) % n]
            right = masks[a + 1]
            out[a + 2] = 1 if left == right else (2 if left == 1 else 3)
        elif sum(flags[a : a + 3]) == 2:
            for i in range(3):
                src, dst = a + i, a + (i + 1) % 3
                if flags[src] and flags[dst]:
                    out[src] = 2
                    out[dst] = 2 if signs[src] == 1 else 3
    if protected is not None:
        out = [2 if j == 1 else j for j in out]
    return out


def influence(n, protected=None):
    edges = set()
    all_success_menu = set()
    for assignment in product((-1, 0, 1), repeat=n):
        flags = tuple(bool(bit) for bit in assignment)
        before = indices(flags, assignment, protected)
        if all(flags):
            all_success_menu.add(before[2])
        for h, sign in enumerate(assignment):
            if sign != 1:
                continue
            flip = assignment[:h] + (-1,) + assignment[h + 1 :]
            after = indices(flags, flip, protected)
            assert before[h] == after[h]
            for target in range(n):
                if before[target] != after[target]:
                    edges.add((h, target, before[h]))
    return edges, all_success_menu


def main():
    n = 6
    cycle = {(a + i, a + (i + 1) % 3, 2) for a in range(0, n, 3) for i in range(3)}
    extra = {(a, (a + 5) % n, 1) for a in range(0, n, 3)}
    extra.update((a + 1, a + 2, 1) for a in range(0, n, 3))
    full, menu = influence(n)
    assert full == cycle | extra and menu == {1, 2, 3}
    for assignment in product((-1, 1), repeat=n):
        reduced, _ = influence(n, assignment)
        assert reduced == cycle
    k, m, b = 3, 1, 3
    q = Fraction(1, 2**k)
    p = q / (1 - 2 * (1 - 2 ** (m + 1) * q) / b)
    assert p == Fraction(3, 16) > q
    print(
        "Verified all 729 flag/sign prescriptions per graph and 64 protected assignments."
    )
    print("Full component 6. Reduced components 3 + 3. p =", p, "q =", q)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
