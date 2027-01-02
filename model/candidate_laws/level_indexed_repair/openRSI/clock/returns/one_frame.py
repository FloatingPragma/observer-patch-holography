"""Reversed order at 23 on the ordinary three-probe panel."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

PACKET = run_path(str(Path(__file__).with_name("packets.py")))


def records(row):
    words = PACKET["books"](row)
    incoming, maxima = PACKET["marks"](row, words)
    money = {(u, i): g for u, i, g in row[6]}
    assert len(money) == len(row[6])
    here = {}
    for i, (u, seq) in enumerate(words.items()):
        tape = bytes.fromhex(row[7][i])
        assert all(z < 8 for z in tape)
        count = 0
        out = []
        for j, v in enumerate(seq):
            frame = None
            if v > 0:
                frame = incoming[u][count]
                count += 1
            held = maxima[u][count - 1] if count else (0, 0)
            out.append((v, tape[j], money.pop((u, j), 0), frame, held))
        here[u] = out
    assert not money
    return words, here


def nth(seq, v, number):
    return [j for j, op in enumerate(seq, 1) if op == v][number - 1]


def test(left, right, offset):
    (u, a), (v, b) = left, right
    h = offset
    rx, ry = 23 + h, 85 + 4 * h
    ix, iy = 133 + 6 * h, 299 + 14 * h
    for w in (u, v):
        assert nth(w[38], -23, rx) == ix
        assert nth(w[40], -23, ry) == iy
        assert w[38][ix - 2] == 21
        assert nth(w[38], 21, rx) == ix - 1
        assert sum(z > 0 for z in w[38][:ix]) == 66 + 3 * h

    # Repeated complete signed prefixes, with all posted local grants.
    for site, size in ((38, ix), (40, iy)):
        assert [e[:3] for e in a[site][:size]] == [e[:3] for e in b[site][:size]]
    assert a[40][:iy] == b[40][:iy]
    diff = [i for i in range(ix) if a[38][i][:4] != b[38][i][:4]]
    assert diff == [ix - 2]
    z = 42 + 2 * h
    assert a[38][ix - 2][3] == (z, z)
    assert b[38][ix - 2][3] == (z + 1, z)

    assert a[38][ix - 1][4][0] == z and b[38][ix - 1][4][0] == z + 1

    # Two common reference contacts at each step, in either direction.
    sites = (19, 8, 21, 38, 23, 40)
    for x, y in zip(sites, sites[1:]):
        for n in (1, 2):
            for site, op in ((x, -y), (y, x)):
                size = nth(u[site], op, n)
                assert a[site][:size] == b[site][:size]
    for x in (38, 40):
        for site, op in ((x, -23), (23, x)):
            size = nth(u[site], op, 2)
            assert a[site][:size] == b[site][:size]
    p = nth(u[19], 8, 2)
    assert a[19][:p] == b[19][:p]

    def at23(w):
        return nth(w[23], 38, rx), nth(w[23], 40, ry)

    early, late = at23(u), at23(v)
    assert early[0] < early[1] and late[1] < late[0]
    return early, late


def control(left, right):
    # Independent second incoming route in the worked example.
    for w, pos in ((left[0], 260), (right[0], 261)):
        assert nth(w[10], -23, 23) == 134
        assert nth(w[23], 10, 23) == pos
    a, b = left[1], right[1]
    assert [e[:3] for e in a[10]] == [e[:3] for e in b[10]]
    assert a[10][:131] == b[10][:131]
    assert a[10][131][3] == (42, 42) and b[10][131][3] == (43, 42)
    assert a[10][132][3] == (41, 43) and b[10][132][3] == (41, 44)
    assert a[23][:257] == b[23][:257]
    assert a[23][257][2] == 1 and b[23][257][2] == 0


def check():
    data = decompress((PACKET["EX"] / "three_probes.json.gz").read_bytes())
    assert sha256(data).hexdigest() == PACKET["ARCHIVES"]["three_probes"]
    rows = json.loads(data)
    assert len(rows) == 384
    assert rows[0][:6] == [False, 0, 0, 0, 2, "000"]
    assert rows[8][:6] == [False, 0, 0, 0, 3, "000"]
    seen = Counter()
    for i, row in enumerate(rows):
        reverse, shift, route, supply, n, bits = row[:6]
        if reverse or n == 4:
            continue
        left = records(row)
        for larger in range(n + 1, 5):
            other = rows[i + 8 * (larger - n)]
            assert other[:6] == [False, shift, route, supply, larger, bits]
            right = records(other)
            positions = test(left, right, shift + n - 2)
            seen[shift, n, larger] += 1
            if i == 0 and larger == 3:
                assert positions == ((261, 262), (262, 259))
                control(left, right)
                print("Entries at 23 for 38 and 40", positions)
    assert seen == {(s, v, w): 32 for s in (0, 7) for v, w in ((2, 3), (2, 4), (3, 4))}
    print("Order reversals by shift and settings", seen)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
