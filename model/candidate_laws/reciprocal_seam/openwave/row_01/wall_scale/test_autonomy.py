"""Exact five-record counterexample. Python standard library and local receipts only."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import struct
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
SPHERE = HERE.parents[2] / "runs/level4-seed2026120113.npz"
COLUMN = HERE.parents[1] / "row_02/electron_weighing/conjugate_reference/native.json"
COLOUR = {480, 481, 290, 401, 494, 403, 489, 400, 402}
UPPER, LOWER = {291, 288}, {406, 491}
TIP = {483, 480, 481, 290, 291, 288}


def test_bridge():
    assert sha256(SPHERE.read_bytes()).hexdigest() == (
        "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593"
    )
    with ZipFile(SPHERE) as f:

        def rows(name, fmt):
            data = f.read(name + ".npy")
            assert data[:8] == b"\x93NUMPY\x01\x00"
            start = 10 + int.from_bytes(data[8:10], "little")
            return list(struct.iter_unpack(fmt, data[start:]))

        n = rows("neighbors", "<3I")
        rev = rows("reverse", "3B")
        r = rows("primary_rows", "48B")
    graph = [set() for _ in n]
    for i, peers in enumerate(n):
        for slot, j in enumerate(peers):
            back = rev[i][slot]
            assert (n[j][back], rev[j][back]) == (i, slot)
            enrolled = (r[i][7] >> slot) & (r[j][7] >> back) & 1
            assert bool(enrolled) == (r[i][4 + slot] >> 4 != 3)
            if enrolled:
                graph[i].add(j)
    assert n[483][1] == 482 and n[482][1] == 483
    assert (r[483][5], r[482][5]) == (4, 1)
    assert r[483][10:12] == r[482][10:12] == (3, 0)

    def component(root):
        reached, pending = set(), [root]
        while pending:
            x = pending.pop()
            if x not in reached:
                reached.add(x)
                pending.extend(graph[x] - {482, 483})
        return reached

    assert component(483) == TIP
    assert len(COLOUR | UPPER | LOWER) == 13
    for colours in (COLOUR, COLOUR - {480} | {0}):
        singles = colours | UPPER | LOWER
        assert singles <= TIP | component(482)
        assert graph[482] - singles == {483}


def test_prices_and_reversible_column():
    terms = json.loads(COLUMN.read_bytes())["birth_branches"]
    assert [
        (
            t["coin"],
            t["collar"],
            t["left"],
            t["right"],
            t["amplitudeHalves"],
            t["changeThirds"],
        )
        for t in terms
    ] == [
        (c, -2, a, b, amp, j)
        for c in range(2)
        for a, b, amp, j in [(4, 5, 1, 0), (5, 4, -1, -3)]
    ]
    beta = [0] + [F(t["amplitudeHalves"], 2) for t in terms]
    v = [1] + [-z for z in beta[1:]]
    ids = range(5)
    J = [[int(i == j) - v[i] * v[j] for j in ids] for i in ids]
    assert [row[0] for row in J] == beta
    for i, j in product(ids, repeat=2):
        assert J[i][j] == J[j][i]
        assert sum(J[i][k] * J[k][j] for k in ids) == (i == j)
    assert all(sum(a * a for a in row) == 1 for row in J)

    # Three exact inputs suffice for the quadratic identities.
    for t in map(F, (0, F(1, 4), F(1, 2), 1, -1)):
        q = {4: -3 * t, 5: -3 * (1 - t)}
        assert len(COLOUR) + len(UPPER) * q[4] + len(LOWER) * q[5] - 3 == 0
        x = len(COLOUR & TIP) + len(UPPER & TIP) * q[4]
        for f in (x, x - 1):
            work = [((f + q[r["left"]]) ** 2 - f * f) / 36 for r in terms]
            if f == x:
                assert work[0] == t * (5 * t - 2) / 4
                assert work[0] - work[1] == (1 - 2 * t) * (1 - 4 * t) / 4
                if t == F(1, 4):
                    assert work == [-F(3, 64)] * 4
            energy = [0] + [w + F(3, 64) for w in work]
            commutes = all(
                J[i][j] * (energy[i] - energy[j]) == 0
                for i, j in product(ids, repeat=2)
            )
            assert commutes == (f == x and t == F(1, 4))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    test_bridge()
    test_prices_and_reversible_column()
    print(
        "Bridge and both backgrounds checked. Quarter field work on each term: -3/64."
    )
