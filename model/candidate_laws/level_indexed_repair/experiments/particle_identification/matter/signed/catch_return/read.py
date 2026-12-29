"""Derive the six gains from paid counts and compare six locally settled bills."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CATCH = HERE.parents[2] / "photon/charged_target/converted_pair"
OLD = run_path(str(CATCH / "opened_x_read.py"))
load, peers, slot, priced = (OLD[k] for k in ("load", "peers", "SLOT", "PRICED"))
RING = (OLD["X"], 32676876, 32670739, 32670748, 32670725, 32676866)
X, L, _, _, _, R = RING
EXT = tuple((set(peers(u)) - set(RING)).pop() for u in RING)
SIDE = EXT[-1]


def batch(row, source):
    assert row["opening"] == row["final"]
    first = priced(row["opening"], RING)
    sent, got = Counter(), Counter()
    for u in RING:
        stock, k = first[u]
        assert stock == 1
        stock += 40 * (u == source)
        for code in bytes.fromhex(row["internal"][str(u)]):
            if code < 3:
                assert k == code and stock >= 2
                sent[u, peers(u)[k]] += 1
                k, stock = (k + 1) % 3, stock - 1
            else:
                (v,) = [v for v in RING if u in peers(v) and slot(v, u) == code]
                got[v, u] += 1
                stock += 1
        assert (stock, k) == first[u]
    out = []
    assert set(map(int, row["exits"])) == set(EXT)
    for u, v in zip(RING, EXT, strict=True):
        raw = bytes.fromhex(row["exits"][str(v)])
        assert raw == bytes([slot(u, v)]) * len(raw)
        out.append(len(raw))
        got[u, v] += len(raw)
    assert got == sent and sum(out) == 40
    return out


def calibrate(data):
    old = load(CATCH / "opened_x.json.gz")
    gains = OLD["calibrate"](old["settings"])
    OLD["flights"](old["flights"], gains)
    assert EXT[0] == OLD["D"] and SIDE in OLD["OUT"]
    assert (gains[EXT[0]], gains[SIDE], gains[L], gains[R]) == (-1, 0, -4, -4)
    counts = {u: batch(data[str(u)], u) for u in RING}

    # Anchor the common gain on three fresh outer counters and the fourth
    # gain with just the two former outer readers L and R.
    def equation(u):
        d, a, b, c, s, zero = counts[u]
        return a + b + c, s, 40 * gains[u] - d * gains[EXT[0]] - zero * gains[SIDE]

    a, b, e = equation(L)
    c, d, f = equation(R)
    det = a * d - b * c
    assert det
    tied, separate = (d * e - b * f) / det, (a * f - c * e) / det
    boundary = (gains[EXT[0]], tied, tied, tied, separate, gains[SIDE])
    h = dict(zip(EXT, boundary, strict=True))
    for u in RING:
        h[u] = sum(w * n for w, n in zip(boundary, counts[u], strict=True)) / 40
    assert all(3 * h[u] == sum(h[v] for v in peers(u)) for u in RING)
    assert [h[u] for u in RING] == [-3, -4, F(-19, 4), -6, -9, -4]
    assert h[X] == gains[X]
    return h


def cash_value(u, receipt, panel, h, *, changed_doors=False):
    before = priced({str(u): receipt["before"]}, [u])[u]
    previous = {str(u): panel["prices"][str(u)]}
    assert before[0] == priced(previous, [u])[u][0]
    if not changed_doors:
        assert receipt["before"] == previous[str(u)]
    assert priced({str(u): receipt["after"]}, [u])[u] == (1, 0)
    entries = receipt["words"]
    assert set(map(int, entries)) == {u, *peers(u)}
    for name, (debit, credit, _) in entries.items():
        if name in panel["clocks"]:
            assert [credit, debit] == panel["clocks"][name]
    raw = bytes.fromhex(entries[str(u)][-1])
    grants = receipt["grants"]
    assert len(raw) == before[0] + grants - 1 and raw
    assert raw == bytes((before[1] + j) % 3 for j in range(len(raw)))
    bill = -grants * h[u]
    for k, v in enumerate(peers(u)):
        received = bytes.fromhex(entries[str(v)][-1])
        assert received == bytes([slot(u, v)]) * raw.count(k)
        bill += len(received) * h[v]
    return bill


def main():
    data = load(HERE / "books.json.gz")
    h = calibrate(data["standards"])
    native = load(CATCH / "moving_charge.json.gz")["rows"]
    counter = load(HERE / "reversed.json.gz")
    openings = load(CATCH / "opened_x.json.gz")["flights"]
    expected = {
        (s, c, v)
        for s in (-1, 1)
        for c, v in (("flight", X), ("last", X), ("flight", OLD["N"]), ("blank", X))
    }
    assert set(data["rows"]) == {f"{s}/{c}/{v}" for s, c, v in expected}
    assert counter.keys() == data["rows"].keys()
    for key, row in data["rows"].items():
        old = native[key]
        path = row["path"]
        assert path == [step["ticket"] for step in old["steps"][:6]]
        before = old["admitted"]
        after = old["steps"][5]["after"] if path else old["clear"]
        actual = []
        for u in RING:
            early = cash_value(u, row["initial"][str(u)], before, h)
            late = cash_value(u, row["final"][str(u)], after, h)
            actual.append(late - early)
        if path:
            assert [step[:2] for step in path] == [
                [u, v] for u, v in zip(RING, (*RING[1:], X), strict=True)
            ]
            for u, v, a, b in path:
                assert peers(u)[a] == v and slot(u, v) == b
            theory = [h[u] - h[v] for u, v in zip(RING, (*RING[1:], X), strict=True)]
            assert actual == theory == [1, F(3, 4), F(5, 4), 3, -5, -1]
            dx, dr, do = actual[0], actual[-1], actual[-2]
            assert 2 * dx - do == 7 and do - 2 * dr == -3
        else:
            assert actual == [0] * 6

        reverse = counter[key]
        opening = openings[key]
        assert reverse["prefix"] == opening["prefixSHA256"]
        assert reverse["capture_ticket"] == (
            bytes(opening["pay"][2:]).hex() if opening["pay"] else ""
        )
        order = (X, *RING[:0:-1])
        target_path = (
            [
                [u, v, peers(u).index(v), slot(u, v)]
                for u, v in zip(order, (*order[1:], X), strict=True)
            ]
            if path
            else []
        )
        assert reverse["path"] == target_path
        changed = [
            cash_value(u, reverse["final"][str(u)], after, h, changed_doors=True)
            - cash_value(u, reverse["initial"][str(u)], before, h, changed_doors=True)
            for u in RING
        ]
        assert changed == [-actual[(i - 1) % 6] for i in range(6)]
        if path:
            assert changed == [1, -1, F(-3, 4), F(-5, 4), -3, 5]
            assert actual[0] + changed[0] == 2
            assert 3 * (actual[0] - changed[0]) - 2 * (actual[-1] - changed[-1]) == 12

    # The general gain family is affine, so two distinct values certify the
    # identities for every real r. Equality controls attain each minimax bound.
    def wake(r):
        left_gain = -8 - r
        outer_gain = 3 * r - (-3) - 0
        return -3 - left_gain, r - (-3), outer_gain - r

    for r in (-4, 0):
        dx, dr, do = wake(r)
        assert 2 * dx - do == 7 and do - 2 * dr == -3 and dx + (-3 - r) == 2
        assert 3 * (dx - (-3 - r)) - 2 * (dr - (-do)) == 12
    dx, _, do = wake(F(-8, 3))
    assert dx == -do == F(7, 3)
    _, dr, do = wake(-2)
    assert dr == -do == 1
    r = F(-14, 5)
    dx, dr, do = wake(r)
    assert dx - (-3 - r) == -(dr + do) == F(12, 5)
    print("Six ring gains:", *(h[u] for u in RING))
    print("Signed discharge changes on the free return: +1, +3/4, +5/4, +3, -5, -1.")
    print("Reversing the free circuit: +1, -1, -3/4, -5/4, -3, +5 on the same readers.")
    print(
        "Four stationary controls give zero. Any compatible split leaves at least one D unit at O or R."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
