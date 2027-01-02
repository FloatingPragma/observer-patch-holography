"""Do the registered changes of a single unit reach both observers in time?"""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "reserve.py"))
F = V["F"]
DIGEST = "bdf9cd5cbddf783004996fc7742b30a592e88b964daae8ca385b88f6efda1d77"


def panel():
    return F["R"]["read"](HERE / "phase.json.gz", DIGEST)


# X, trigger, target receipt, hold, first differing past, first differing
# marks, target raw marks on the lower-X arm, common reading on the other.
CASES = [
    (104, 80, 31, 0, 32, (34, 33), (150, 150), 150),
    (104, 80, 31, 9, 29, (31, 33), (153, 150), 150),
    (104, 80, 31, 10, 29, (31, 31), (153, 147), 150),
    (208, 150, 61, 0, 63, (64, 65), (180, 180), 180),
    (208, 150, 61, 13, 59, (61, 63), (183, 180), 180),
    (208, 150, 61, 14, 59, (61, 61), (183, 177), 180),
    (416, 290, 124, 10, 122, (124, 123), (246, 240), 243),
]


def check():
    old = {tuple(key): rows for key, *rows in F["read"]() if not key[3]}
    records = panel()
    assert [key for key, *_ in records] == [
        [r, 0, 0, 0, 113, 118] for r in (False, True)
    ]
    for key, *rows in records:
        rev = key[0]
        arm = {tuple(r[0]): r for r in rows}
        assert len(rows) == len(arm) == 2 * len(CASES)
        for x, k, j, d, n, local, marks, b in CASES:
            pair = [arm[z, d, k] for z in (x, 1040 - x)]
            for r in pair:
                z = r[0][0]
                grant, initial, (w, raw), *_ = old[tuple(key)][z // 104]
                assert grant == [3, z, 10, 1040 - z] and r[1] == initial
                assert min(V["trigger"](r, rev)) >= j
                assert list(map(len, r[3])) == list(map(len, w))
                assert r[3][::7] == w[::7]
                assert (r[3] == w and r[4] == raw) == (d == 0 or z > x)
                for t, values in enumerate(r[4]):
                    assert all(
                        v == raw[t][i]
                        for i, v in enumerate(values)
                        if v <= initial[1 - t]
                    )
            assert V["split"](pair, rev) == ((n, n), local)
            assert [tuple(vals[j - 1] for vals in r[4]) for r in pair] == [
                marks,
                (b, b),
            ]
            if x == 208 and d == 14:
                assert pair[0][4][1][j] == pair[1][4][1][j]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
    print("Both priorities agree with all five delayed forecasts and both controls.")
