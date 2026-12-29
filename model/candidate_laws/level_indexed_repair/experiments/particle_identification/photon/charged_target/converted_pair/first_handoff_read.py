"""Read the first ordinary payment under two calibrated exterior gain choices.

Source change is relative to the price just before its deposit. Payee change
is relative to the later, deposit-available cut. In the physical B→D→B case
B has itself paid between the first two cuts. A payee whose door is fixed needs
only its measured holding increment; its uncalibrated exterior door offset
cancels. All further motions and possible larger dressed carriers are open.
"""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXT = run_path(str(HERE / "extended_read.py"))
JOIN, load, peers = (EXT[k] for k in ("JOIN", "load", "peers"))
D, M, K, J, P, N, B, C, L, R, E, V, X, G = (
    EXT[k]
    for k in ("D", "M", "K", "J", "P", "N", "B", "C", "L", "R", "E", "V", "X", "G")
)
SOURCES = (D, M, K, J)


def calibration():
    data = load(HERE / "extended.json.gz")
    EXT["read"](data)
    rows = data["settings"]
    dose = EXT["DOSE"]
    counts = {
        u: EXT["read_batch"](rows[f"blank/{u}"], [u] * dose)[0] for u in EXT["WORKERS"]
    }
    groups = EXT["GROUPS"]
    refs = EXT["REFERENCES"]
    matrix = [[sum(counts[u][v] for v in group) for group in groups] for u in refs]
    gains, _ = JOIN["solve"](matrix, [dose * h for h in refs.values()])
    result = dict.fromkeys(EXT["EXITS"], 0)
    for group, x in zip(groups, gains, strict=True):
        result.update(dict.fromkeys(group, x))

    def at(left):
        out = result | {L: left, R: 21 - left}
        return out | {u: F(EXT["counted"](out, counts[u]), dose) for u in counts}

    assert result[L] == result[R] == F(21, 2)
    return at


def spill(weights, u, v):
    return weights[u] - weights[v], weights[v]


def full_transfer_gains(at, u, v):
    # The calibrated per-grant counts are fixed; every source response is an
    # affine function of the adjustable L gain, with R=21−L.
    a = at(0)
    b = at(1)
    intercept = spill(a, u, v)[0]
    slope = spill(b, u, v)[0] - intercept
    if not slope:
        assert intercept != 0
        return set()
    left = -F(intercept, slope)
    h = at(left)
    assert h[u] == h[v]
    return {left} if h[u] != 0 else set()


def ticket(u, v):
    return [u, v, peers(u).index(v), JOIN["J"]["COLD"]["from_payer"](u, v)]


def verify(data):
    scales = calibration()
    primary, alternate = scales(F(21, 2)), scales(12)
    assert [primary[u] for u in SOURCES] == [-1, -2, F(7, 2), F(9, 2)]
    assert [alternate[u] for u in SOURCES] == [-1, -2, 4, 4]
    assert [primary[u] for u in (L, R, E, V, X)] == [F(21, 2), F(21, 2), -3, -3, -3]
    assert [alternate[u] for u in (L, R, E, V, X)] == [12, 9, -3, -3, -3]
    op = load(HERE / "paired_star.json.gz")["trials"]
    decode = JOIN["J"]["COLD"]["BASE"]["BASE"]["decode_prefix"]
    assert set(data) == {"rows"}
    rows = data["rows"]
    checked = set()
    transfers = {}
    for turn in (-1, 1):
        for case in ("flight", "last", "blank"):
            ref = op[f"{turn}/{case}"]
            for u in SOURCES:
                optical = u == D and case != "blank"
                for v in peers(u):
                    tag = f"{turn}/{case}/{u}/{v}"
                    row = rows[tag]
                    checked.add(tag)
                    assert set(row) == {
                        "source",
                        "prefix",
                        "arrive",
                        "pay",
                        "before",
                        "available",
                        "after",
                    }
                    prefix = ref["prefixes"]["at_D" if optical else "final"]
                    assert row["source"] == ref["start"] and row["prefix"] == prefix
                    route = decode(prefix, row["source"])
                    if optical:
                        assert route[-2:] == [B, D] and row["arrive"] == ticket(B, D)
                    else:
                        assert row["arrive"] is None
                    assert row["pay"] == ticket(u, v)
                    before, available, after = (
                        JOIN["FLUX"]["priced"](row[s], (u, v))
                        for s in ("before", "available", "after")
                    )
                    door = peers(u).index(v)
                    assert (before[u], available[u], after[u]) == (
                        (1, door),
                        (2, door),
                        (1, (door + 1) % 3),
                    )
                    n, k = before[v]
                    if optical and v == B:
                        assert n == 2 and peers(v)[k] == D
                        assert available[v] == (n - 1, (k + 1) % 3)
                    else:
                        assert available[v] == (n, k)
                    n, k = available[v]
                    if v == P and u in (K, J):
                        assert n == 0
                    assert after[v] == (n + 1, k)
                    for mode, h in enumerate((primary, alternate)):
                        price = JOIN["value"]
                        deposit = price(u, available[u], h) - price(u, before[u], h)
                        remnant = price(u, after[u], h) - price(u, before[u], h)
                        received = h[v] * (after[v][0] - available[v][0])
                        assert deposit == h[u] and deposit == remnant + received
                        assert (remnant, received) == spill(h, u, v)
                        assert remnant != 0
                        assert transfers.setdefault(
                            (mode, u, v), (remnant, received)
                        ) == (remnant, received)
    assert checked == set(rows) and len(checked) == 72
    assert {v: transfers[0, D, v] for v in peers(D)} == {
        B: (-1, 0),
        N: (-1, 0),
        X: (2, -3),
    }
    eligible = {
        u: {(v, a) for v in peers(u) for a in full_transfer_gains(scales, u, v)}
        for u in SOURCES
    }
    assert eligible == {
        D: set(),
        M: set(),
        K: {(P, 9), (E, -9)},
        J: {(P, 15), (R, F(39, 2))},
    }
    # For every real alpha, at least one of K or J leaves an absolute
    # remnant of one or more on *every* door. Each remnant is affine in
    # alpha. Verify its magnitude is nondecreasing away from alpha=12 on
    # the relevant half-line. At 12 each can attain the bound by paying P.
    nearby = scales(13)
    for u, direction in ((K, 1), (J, -1)):
        for v in peers(u):
            r = spill(alternate, u, v)[0]
            slope = spill(nearby, u, v)[0] - r
            assert abs(r) >= 1 and r * slope * direction >= 0
        assert transfers[1, u, P] == (1, 3)
    return transfers


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "first_handoff.json.gz"))
    print(
        "72 payments: the work moves, and every tested D/M/K/J first door leaves a signed remnant in both calibrations."
    )
    print(
        "At D, paying N or B retains −1; paying X leaves +2 at D and delivers −3 to X."
    )
