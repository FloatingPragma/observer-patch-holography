"""Three-state ties and gaps on the sixteen minimal words of complexity five."""

from pathlib import Path
from runpy import run_path

# A chooses between the first two edges fairly. B and C take the next two.
# The last digit names the start. Edge 3*bit+destination uses A=0, B=1, C=2.
TIES = {
    "00001": "12031",
    "00010000": "15021",
    "000110": "15041",
    "001011": "14502",
    "0100101": "12231",
    "010011": "13231",
    "010100": "01312",
    "0110010": "14502",
    "0110111": "34231",
    "011100": "15231",
}
GAPS = {
    "0011000": 4841,
    "0011010": 3255,
    "001110": 9937,
    "0101110": 8649,
    "0111010": 8771,
    "01110110": 13935,
}
D = 64


def matches(word, code):
    a, b, c, d, start = map(int, code)
    rows = [(a, b), (c, c), (d, d)]
    ways = [1] * 3
    for bit in reversed(word):
        ways = [sum(ways[j % 3] for j in row if j // 3 == int(bit)) for row in rows]
    return ways[start]


def upper(word, lo, hi, rows):
    """Suffix bounds, with one factor D**2 in the scale per letter."""
    values = [(1, 1, 1)]
    for bit in reversed(word):
        q = values[-1]
        i, j, k = sorted(range(3), key=q.__getitem__, reverse=True)
        out = []
        for z in range(3):
            high, _, low = rows[3 * bit + z]
            # At most high[i] on the best and at least low[k] on the worst.
            expect = D * q[j] + high[i] * (q[i] - q[j]) + low[k] * (q[k] - q[j])
            out.append(expect * (D - lo[z] if bit else hi[z]))
        values.append(out)
    return values


def split(word, lo, hi, V, U, cap):
    """Heuristic only. Favor a parameter wanted at opposite ends on two uses."""
    p = [(1 if x >= cap else 0) for x in U[-1]]
    G = [[0] * 3 for _ in range(2)]
    C = [[0] * 3 for _ in range(6)]
    E = [[0] * 3 for _ in range(6)]
    for t, bit in enumerate(word):
        b = bit * 3
        q = U[-t - 2]
        i, j, k = sorted(range(3), key=q.__getitem__, reverse=True)
        f = [0] * 3
        for z in range(3):
            if not p[z]:
                continue
            h, m, lower = V[b + z]
            a = min(h[i], D - lower[j] - lower[k])
            c = max(lower[k], D - h[i] - h[j])
            d = D - a - c
            e = D - lo[z] if bit else hi[z]
            s = p[z] * e
            G[bit][z] += p[z] * (a * q[i] + d * q[j] + c * q[k])
            f[i] += s * a
            f[j] += s * d
            f[k] += s * c
            for v, x in [(i, a), (j, d), (k, c)]:
                if h[v] <= lower[v]:
                    continue
                if x > m[v]:
                    w = max(
                        (
                            q[u]
                            for u, y in [(i, a), (j, d), (k, c)]
                            if u != v and y < h[u]
                        ),
                        default=q[v],
                    )
                    C[b + z][v] += s * (x - m[v]) * (q[v] - w)
                if x < m[v]:
                    w = min(
                        (
                            q[u]
                            for u, y in [(i, a), (j, d), (k, c)]
                            if u != v and y > lower[u]
                        ),
                        default=q[v],
                    )
                    E[b + z][v] += s * (m[v] - x) * (w - q[v])
        p = f
    best = 0
    pick = None
    for z in range(3):
        d = hi[z] - lo[z]
        if d > 1:
            x = sum(
                G[0][v] * max(0, hi[v] - (lo[z] + hi[z]) // 2) for v in range(z + 1)
            )
            y = sum(G[1][v] * max(0, (lo[z] + hi[z]) // 2 - lo[v]) for v in range(z, 3))
            score = (x + cap // 128) * (y + cap // 128)
            if score > best:
                best = score
                pick = (-1, z)
    for r in range(6):
        for z in range(3):
            if V[r][0][z] - V[r][2][z] > 1:
                score = (C[r][z] + cap // 128) * (E[r][z] + cap // 128)
                if score > best:
                    best = score
                    pick = (r, z)
    return pick


def cover(word, lo, hi, rows):
    cap = D ** (2 * len(word)) // 5
    values = upper(word, lo, hi, rows)
    if max(values[-1]) < cap:
        return 1
    r, z = split(word, lo, hi, rows, values, cap)
    if r == -1:
        mid = (lo[z] + hi[z]) // 2
        assert lo[z] < mid < hi[z]
        left = [min(mid, x) if j <= z else x for j, x in enumerate(hi)]
        right = [max(mid, x) if j >= z else x for j, x in enumerate(lo)]
        return 1 + cover(word, lo, left, rows) + cover(word, right, hi, rows)
    nodes = 1
    for side in (0, 2):
        h, m, lower = map(list, rows[r])
        assert lower[z] < m[z] < h[z]
        (h if side == 0 else lower)[z] = m[z]
        lower = [max(x, D - sum(h) + y) for x, y in zip(lower, h)]
        h = [min(x, D - sum(lower) + y) for x, y in zip(h, lower)]
        child = rows.copy()
        child[r] = (h, [(x + y) // 2 for x, y in zip(h, lower)], lower)
        nodes += cover(word, lo, hi, child)
    return nodes


def check():
    audit = Path(__file__).resolve().parents[1] / "four_states/audit.py"
    words = run_path(str(audit))["generators"]()
    assert set(TIES).isdisjoint(GAPS)
    assert set(TIES) | set(GAPS) == words
    for word, code in TIES.items():
        assert 4 * matches(word, code) == 2 ** len(word)
    print(len(TIES), "fair choices attaining one quarter")
    for word, expected in GAPS.items():
        rows = [([D] * 3, [D // 2] * 3, [0] * 3)] * 6
        nodes = cover(tuple(map(int, word)), [0] * 3, [D] * 3, rows)
        assert nodes == expected, (word, nodes)
        print(word, nodes, "boxes, strictly below one fifth")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
