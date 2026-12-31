"""Read the two trigger comparisons and transfer the short return to the work route."""

from pathlib import Path
from runpy import run_path
import sys

G = run_path(str(Path(__file__).with_name("peer_guide_read.py")))
B, S, D, K, P, Z = (G[k] for k in ("B", "S", "D", "K", "P", "Z"))
X, Y, U, V = (S[k] for k in ("X", "Y", "U", "VEND"))
path, span, panels = (D[k] for k in ("path", "span", "panels"))
PINS = {
    "window": "03d7e2e1f669c8d94bb2f481aff1f17328292deaeb1288ffcb889ef1d7342e42",
    "arc": "43f9a6db504a0f892303843d58c59bc48afa6caa1c45293d78fd3467d2ca1edd",
    "reroute": "16b020ef22c7df23e38db86692ef9261f331c85a4e68fb399c5e0701545e9a5e",
}
# The ordered junctions and outer neighbours between the two returns.
ROAD = (85, 114, 151, 188, 147, 184, 145, 186, 149, 112, 141, 104, 137,
        102, 139, 106, 143, 182, 229, 268, 219)
OPENINGS = {
    "last": (1, {"215": "050204", "260": "04000501", "264": "01", "315": "0302"}, [(V, X)]),
    "first": (3, {"215": "05", "264": "01"}, [(U, X)]),
    "other": (4, {"33": "00", "52": "03"}, [(X, U)]),
    "both": (3, {}, []),
}


def window(chart, rows, times):
    """The release alone must not supply the controller orders."""
    assert len(rows) == 20
    tails, short = {}, {}
    grants = [[264, 8, 1], [33, 112, 1]]
    for n in range(1, 6):
        for name, (meeting, prefix, _) in OPENINGS.items():
            row = rows[f"{n}/{name}"]
            assert row["prefix"] == prefix
            assert all(row["books"][h].startswith(word) for h, word in prefix.items())
            assert row["grants"] == (grants[::-1] if name == "other" else grants)
            if name == "first":
                assert dict(row, prefix={}) == rows[f"{n}/both"]
            payers = (77, 139) if n == meeting else (77,) if n < meeting else (139,)
            K["opening"](chart, row, 106, *payers, (143,))
            # Use only the delivered words and mounting here. Check the
            # trigger inequalities separately in the timing construction.
            adj = panels(chart, dict(row, prefix={}))
            assert path(adj, X, Y) == times[n]
            v = path(adj, U, V)
            assert short.setdefault(2, v) == v
            if n == meeting:
                for start, size in ((Y, 11), (V, 14)):
                    part = path(adj, start, (106, 143, 1))
                    assert len(part) == size and tails.setdefault(start, part) == part
    return short


def junction(chart, row, left, at, right, n, k, u):
    """Predict all payers up to the first issue. Return a staffed finish."""
    if n-1 == u-k:
        payers = sorted((left, right))
    else:
        payers = [left if n == 1 else right]
    tape = bytes.fromhex(row["books"][str(at)])
    dest = chart[at][0][tape[len(payers)]]
    K["opening"](chart, row, at, *payers, (dest,))
    if at == 229:
        assert dest == 6452
        # The registered endpoint failed. Only for the retrospective
        # calculation take the next issue in the same intake.
        if len(payers) == 2:
            K["opening"](chart, row, at, *payers, (6452,), (182,))
        dest = 182
    else:
        assert dest != 6452
    assert 3 + chart[dest][1].index(at) in bytes.fromhex(row["books"][str(dest)])
    return at, dest, 1


def transfer(chart, rows, times, returns, repeat):
    last = 17 if repeat else 14
    assert len(rows) == 4*(last-1)
    source = 174 if repeat else 170
    for k in range(2, last+1):
        index = k-1 if repeat else k+5
        a, h, b = ROAD[index-1:index+2]
        pair = []
        for n in (1, 2):
            for u in (k, k+1):
                row = S["mounted"](rows[f"{k}/{n}/{u}"], [[100, 82, 1], [source, 25 if repeat else 33, 1]])
                K["opening"](chart, row, 135, 100, source, (174,), (100,))
                end = junction(chart, row, a, h, b, n, k, u)
                adj = panels(chart, row)
                t, r = path(adj, X, Y), path(adj, U, V)
                assert t == times[n] and returns.setdefault(u, r) == r
                if n-1 == u-k:
                    gate = (100, 135, 1)
                    left = span(adj, gate, X, Y, (a, h, 1), end)
                    right = span(adj, gate, U, V, (b, h, 1), end)
                    assert left >= t and right >= r
                    pair.append((left-t, right-r))
        assert pair[0] == pair[1]


def check():
    chart, *_ = Z["inputs"]()
    times = D["earlier"](chart)
    rows = {k: P["new_cases"](chart, k, pin) for k, pin in PINS.items()}
    returns = window(chart, rows["window"], times)
    # First prove the whole chain using the repeat alone.
    transfer(chart, rows["reroute"], times, returns, True)
    assert set(returns) == set(range(2, 19))
    work = P["new_cases"](chart, "refit", S["PINS"]["refit"])
    for n in range(10, 14):
        for m in range(17, 21):
            row = work[f"{n}/{m}"]
            adj = panels(chart, S["mounted"](row, [[170, 33, 1]]))
            assert path(adj, U, V) == returns[m-2]
            assert path(adj, X, Y) == times[n]
    transfer(chart, rows["arc"], times, returns, False)
    print("20 openings, 52 first trials with a boundary at 229, 64 repeats. All 16 work settings match.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions. No arguments needed.")
    check()
