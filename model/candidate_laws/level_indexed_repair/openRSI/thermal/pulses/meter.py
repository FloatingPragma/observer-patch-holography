"""Two estimates of the same admitted work and the minimum correction for order."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "headline.py"))
R, S, D = F["R"], F["S"], F["D"]
SITES = (21, 38)
MIRROR = {19: 40, 8: 23, 21: 38, 38: 21, 23: 8, 10: 3, 3: 10, 40: 19, 0: 0}
# Values, weights and error limits in ninths. The receiver here is 38.
CERTS = (
    ((9, 27, 63, 18, -9, 0, 9, -3), 144, -42, 246),
    ((-3, -9, -24, 1, 27, 9, 0, 9), -64, 62, 167),
    ((6, 18, 39, 19, 18, 9, 9, 6), 80, 20, 164),
)


def proof():
    for u, doors in D.items():
        assert sorted(MIRROR[v] for v in doors) == sorted(D[MIRROR[u]])
    for (values, peer, other, error), target in zip(
        CERTS, ((9, 0), (0, 9), (9, 9)), strict=True
    ):
        value = dict(zip(D, values, strict=True))
        value[0] = 0
        assert (value[3], value[10]) == target
        total = 0
        for u, doors in D.items():
            score = peer if u == 21 else other
            costs = [score * (v == 38) + value[v] - value[u] for v in doors]
            assert sum(costs) == 0
            total += max(map(abs, costs))
        assert total == error


def decode(receiver, p, q):
    x, y, total = [peer * p + other * q for _, peer, other, _ in CERTS]
    assert total == x + y == 20 * (4 * p + q)
    return (x, y, total) if receiver == 38 else (y, x, total)


def local(receiver, rev, word):
    return [
        S["SLOTS"][rev, receiver][k - 3] == MIRROR[receiver]
        for k in bytes.fromhex(word)
        if k >= 3
    ]


def bounds(key, words, x, y):
    meter, direct = {}, {}
    for u in SITES:
        w = words[list(D).index(u)]
        incoming = local(u, key[0], w)
        p = sum(incoming)
        assert decode(u, p, len(incoming) - p) == (9 * x, 9 * y, 9 * (x + y))
        t = [0]
        hits = []
        for peer in incoming:
            t.append(t[-1] + (4 if peer else 1))
            if peer:
                hits.append(t[-1])
        meter[u] = t
        code = D[u].index(MIRROR[u])
        launches = [t[j] for j, k in enumerate(bytes.fromhex(w)[1::2], 1) if k == code]
        direct[u] = hits, launches

    # Offset added to 21. Use direct payments first, then every signed path.
    def gap(u):
        return min(
            a - b for a, b in zip(direct[u][0], direct[MIRROR[u]][1], strict=True)
        )

    cuts = -gap(21), gap(38)
    assert cuts[0] < 1 < cuts[1]
    left, right = R["ticks"](words, key[0], SITES)
    hi = min(meter[38][j] - meter[21][i] for i, j in left)
    lo = max(meter[38][j] - meter[21][i] for i, j in right)
    return lo, hi


def check():
    proof()
    rows = R["read"](
        HERE / "records.json.gz",
        "196386d8e023be701743cd8c8db9069e82018f66969e969b2826a74fbf356363",
    )
    totals = []
    for key, *cases in rows:
        for p, grouped, _, words in cases:
            x = p.count(3) * (1040 // len(p))
            limits = bounds(key, words, x, 1040 - x)
            assert limits == ((0, 1) if len(p) == 2 and not grouped else (2, 1))
            totals.append(limits)
    assert totals.count((2, 1)) == 20 and totals.count((0, 1)) == 4
    print(
        "Closed programs",
        len(totals),
        "with reversed offset bounds",
        totals.count((2, 1)),
    )

    cycles = R["read"](
        "cycles.json.gz",
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
    )
    worst = [0, 0, 0]
    intervals = 0
    for key, single, joint in cycles:
        assert len(single) == 2080 and len(joint) == 40
        assert any(single[1040])
        for u in SITES:
            idx = list(D).index(u)
            assert not single[1040][idx]
            for table, x in ((single, 0), (joint, 1)):
                p = q = 0
                histories = [[0], [0], [0]]
                for j, row in enumerate(table, 1):
                    bits = local(u, key[0], row[idx])
                    p += sum(bits)
                    q += len(bits) - sum(bits)
                    for series, actual, estimate in zip(
                        histories, (x, 1, 1 + x), decode(u, p, q), strict=True
                    ):
                        series.append(estimate - 9 * actual * j)
                assert all(s[-1] == 0 for s in histories)
                if u == 21:
                    histories[0], histories[1] = histories[1], histories[0]
                for i, s in enumerate(histories):
                    spread = max(s) - min(s)
                    assert spread <= CERTS[i][-1]
                    worst[i] = max(worst[i], spread)
                intervals += len(table) * (len(table) + 1) // 2
    print(
        "Single-receiver intervals", intervals, "max absolute errors in ninths", worst
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
