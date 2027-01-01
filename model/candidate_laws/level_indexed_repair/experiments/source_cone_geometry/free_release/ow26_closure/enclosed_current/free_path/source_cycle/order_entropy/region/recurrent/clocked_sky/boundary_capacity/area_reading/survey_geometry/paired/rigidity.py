"""Test the signed survey identity on every opening and attain the sharp bound on tickets."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("check.py")))
G = C["G"]
W = Q(21, 36)
R = Q(3, 7), Q(2, 7), Q(2, 7)


def read(panel, trials):
    n = len(trials)
    pairs = Counter(t[1][2][:2] for t in trials)
    q = Q(sum(t[3] for t in trials), n)
    assert q == Q(pairs[0, 2], n)
    rows, cols = (tuple(Q(sum(v for k, v in pairs.items() if k[i] == j), n)
                        for j in range(3)) for i in range(2))
    assert rows == (Q(24, 36), Q(6, 36), Q(6, 36))
    assert cols == (Q(12, 36),)*3
    donor = [t[1] for t in trials if t[0][1] == 33]
    d = len(donor)
    assert Q(d, n) == W
    p = Counter(t[2][:2] for t in donor)
    a, z = Q(p[0, 2], d), Q(p[2, 2], d)
    r0, r1, r2 = R
    assert q == cols[2] - W*z
    assert tuple(Q(sum(p[x, y] for y in range(3)), d) for x in range(3)) == R
    j = G["signed_spokes"](panel, donor)[0, 33]
    assert tuple(row[:2] for row in j[:2]) == ((r1+a+z, r0-a), (r1, r0))
    masks = Counter(G["bond_mask"](last, panel) for _, _, last in donor)
    joint = Q(masks[3]+masks[7], d)
    assert joint == a
    e = j[0][1] - j[1][0]
    m = j[0][0]*j[1][1] - j[0][1]*j[1][0] - joint
    assert m == r0*z - r2*a
    dq = q-Q(10, 36)
    assert m-r2*e == -r0*dq/W
    assert max(abs(e), abs(m)) >= Q(4, 7)*abs(dq)
    print(f"{n} tickets, hit fraction {q}, reciprocity error {e}, minor error {m}")
    return e, m, dq, pairs, j, masks


def run():
    # census() checks all four signed entries and joint inclusion tree by tree.
    panel, marked = C["census"]()
    assert all(w[:2] != (1, 2) for w in marked.values())
    assert R[0]/(W*(1+R[2])) == Q(4, 7)
    path = C["SKY"] / "boundary_capacity/fixed-books.json.gz"
    ref = C["sample"](panel, marked, path, 3456, 2, False)
    base = read(panel, ref)
    assert base[:3] == (0, 0, 0) and base[4] == G["terminal_transfer"]()
    assert base[3] == Counter({(x, y): 2*v for x, row in enumerate(
        ((7, 7, 10), (3, 3, 0), (2, 2, 2))) for y, v in enumerate(row)})

    def exchange(changes):
        # Translate the proposed transfers into opening keys, then read actual
        # trials with those keys. These selections reuse the fixed bank.
        lookup = {(buyer, "".join(map(str, last))): (s, buyer)
                  for (s, buyer), last in marked.items()}
        assert len(lookup) == len(marked)
        shift = {lookup[b, w]: k for b, moves in changes.items() for w, k in moves.items()}
        return read(panel, C["sample"](panel, marked, path, 3456, 2, True, shift))

    sharp = exchange({33: {"2001": -2, "2201": 2, "2002": -1, "2202": 1,
                           "0001": -1, "0201": 1},
                      0: {"0201": -2, "0001": 2, "0202": -2, "0002": 2}})
    assert sharp[:3] == (-Q(1, 42), Q(1, 42), -Q(3, 72))
    quiet = exchange({33: {"0001": 1, "2101": 1, "0101": -1, "2001": -1}})
    assert quiet[:3] == (0, 0, 0) and quiet[4:] == base[4:]
    assert C["entropy_product"](quiet[3]) > C["entropy_product"](base[3])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
