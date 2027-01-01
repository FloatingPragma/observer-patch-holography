"""Check the frozen clock and the marks delivered at 170 on twelve concentration trials."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PAYER = run_path(str(HERE / "payer.py"))
D, W = PAYER["D"], PAYER["W"]
DIGEST = "ec961c48055b41f8dcb242f75e6315adc573f2669c2d66c7741afb6b7bd91323"
ORIGINAL = "6094b623dab202fcb2634751ddf42c2ecf12e50da7a9caf8d3aa724bc66879d1"


def digest(rows):
    return sha256(
        json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def acquire():
    lab = run_path(str(HERE.parents[3] / "radar/dispatch_acquire.py"))
    grants = {
        f"twice7-{u}": (
            (46, 14, 1),
            *((None, t, 7) for t in lab["BUYERS"]),
            (None, u, 2),
        )
        for u in lab["BUYERS"]
    }
    rows = {}
    lab["take"](
        rows, "B", lab["SET"]["SOURCE"]["B"], grants, None, ((170, 131), (170, 135))
    )
    assert digest(rows) == DIGEST


def check():
    D["DIGESTS"]["payer_marks"] = (DIGEST, 12)
    rows = D["archive"]("payer_marks", DIGEST)
    for case in rows.values():
        del case["marks"]["135"]
    assert digest(rows) == ORIGINAL
    seen = set()
    missed_prefix = set()
    missed_halves = set()
    total = 0
    margins = []
    for key, w, r, marks in D["panels"]("payer_marks"):
        u = int(key.split("-")[-1])
        assert key == f"B/twice7-{u}"
        seen.add(u)
        row = D["projection"](w, r, marks)
        prefix = PAYER["lengths"](w, r)
        b = prefix[1]
        x, y = PAYER["dates"](prefix, 10, Fraction(117, 2))
        # Double the units back to the published 46,40,20,117.
        x = [2 * t for t in x]
        y = [2 * t for t in y]
        lower = min(x[i] - y[j - 1] for i, j in enumerate(row[2]) if j)
        upper = min(y[j - 1] - x[i] for i, j in enumerate(row[3]) if j)
        assert min(lower, upper) > 0
        margins.append(min(lower, upper))
        assert min(W["gaps"](row, 30)) == 1
        _, old = W["dates"](row, 30)
        assert (old[32] - old[20]) * (y[20] - y[12]) < (y[32] - y[20]) * (
            old[20] - old[12]
        )

        incoming = [v for inc, v in w[170] if inc]
        stops = [i for i, v in enumerate(incoming) if v == 135]
        sent = [i + 1 for i, e in enumerate(w[135]) if e == (0, 170)]
        delivered = [marks["135"]["170"][i] for i in stops]
        assert r["start"]["135"][0] == 21
        assert b == sent and len(b) == len(stops) == 37
        for j, (n, m) in enumerate(zip(b, delivered, strict=True), 1):
            assert sum(not inc for inc, _ in w[135][:n]) == 3 * j - 1
            assert n == m - 21 + 3 * j - 1
            assert y[j - 1] == 100 * j + 20 * (m - 22)
            total += 1
        points = [b[j - 1] for j in (13, 21, 33)]
        halves = [
            incoming[stops[i - 1] + 1 : stops[j - 1] + 1].count(131)
            for i, j in ((13, 17), (17, 21))
        ]
        if u != 46:
            if points != [76, 124, 196]:
                missed_prefix.add(u)
            if halves != [4, 4]:
                missed_halves.add(u)
        assert points == [76, 124, 196 + (u == 71)]
        assert halves == [4 + (u == 71), 4 - (u in (29, 50))]
        assert [delivered[j - 1] for j in (13, 21, 33)] == [59, 83, 119 + (u == 71)]
        assert (y[20] - y[12], y[32] - y[20]) == (1280, 1920 + 20 * (u == 71))
    assert seen == set(D["BUYERS"]) and min(margins) == 11
    assert missed_prefix == {71} and missed_halves == {29, 50, 71}
    assert total == 444
    print(
        "12 orders, 10/11 prefix forecasts, 8/11 split forecasts,",
        total,
        "dates from local marks",
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for both native traversals.")
    if sys.argv[1:]:
        acquire()
    check()
