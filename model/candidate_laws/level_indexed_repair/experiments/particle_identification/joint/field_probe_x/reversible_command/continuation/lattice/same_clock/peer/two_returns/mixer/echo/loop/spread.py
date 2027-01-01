"""Clock variation over all order-compatible reconstructions of the paired echoes."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

LOOP = run_path(str(Path(__file__).with_name("read.py")))
ECHO, BASE = LOOP["ECHO"], LOOP["BASE"]


def audit(lab, pair, early, double):
    p, _, d, _, _, f, y = lab["sites"]
    key = pair + ("early" if early else "late")
    chart = {int(k): v for k, v in lab["chart"].items()}
    count = ECHO["R"]["replay"](lab, chart, key, {}, echo=66, double=double)
    books = {int(k): bytes.fromhex(w) for k, w in lab["runs"][key]["words"].items()}
    sent, receipts = BASE["match"](chart, books)
    assert len(sent) == count
    _, incoming, todo = BASE["project"](books, sent, ())
    ys = {m: (y, receipts[y][m - 1]) for m in range(22, 71)}
    senders = []
    for u in (p, d):
        issues = [
            (u, i) for i, code in enumerate(books[u], 1) if code == chart[u][0].index(f)
        ]
        senders.append({j: issues[j - 1] for j in range(28, 95)})

    def feasible(line, error, strict):
        # The existing checker uses 84 subunits per dispatch in its witness.
        return LOOP["extension"](
            todo, incoming, senders, ys, lambda m: 84 * line(m), error, 0, int(strict)
        )

    if not double:
        assert feasible(lambda m: Q(4 * m, 3) - Q(1, 6), 0, True)
        return count, Q(1)

    # Verify strict causal paths from both senders to Y and back.
    ia, ja, ib, jb = (48, 63, 52, 68) if early else (51, 67, 51, 67)
    for stream in senders:
        for m, j in ((22, 30), (64, 82)):
            v = stream[j]
            start = (y, ys[m][1] + 1)
            end = next(
                (v[0], i)
                for i in range(v[1] - 1, 0, -1)
                if incoming.get((v[0], i), (None,))[0] == f
            )
            assert sent[start][0] == f and sent[start][1] < incoming[end][1]
        for m, j in ((ia, ja), (ib, jb)):
            a, b = sent[stream[j]], incoming[ys[m]]
            assert a[0] == b[0] == f and a[1] < b[1]

    high = Q(ja - 30, ia - 22)
    low = Q(82 - jb, 64 - ib)

    def limit(m):
        return min(30 + high * (m - 22), 82 + low * (m - 64))

    steps = [limit(m + 1) - limit(m) for m in range(22, 70)]
    assert (min(steps), max(steps)) == (low, high)
    assert feasible(limit, 0, False)
    assert not feasible(limit, 0, True)
    # A strict point from the additive clock comparison. Only existence matters.
    deviation = Q(3, 7) if early else Q(23, 42)
    assert feasible(
        lambda m: 30 + deviation + Q(26, 21) * (m - 22), 84 * deviation + 1, True
    )
    return count, high / low


def check():
    total = 0
    for double in False, True:
        for lab, pair in zip(
            ECHO["archive"]("double" if double else "books"), ("VS", "FS"), strict=True
        ):
            for early, threshold in ((True, Q(99, 91)), (False, Q(481, 435))):
                count, ratio = audit(lab, pair, early, double)
                assert ratio == (threshold if double else 1)
                total += count
    assert Q(99, 91) < Q(21, 20) ** 2 < Q(481, 435)
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
