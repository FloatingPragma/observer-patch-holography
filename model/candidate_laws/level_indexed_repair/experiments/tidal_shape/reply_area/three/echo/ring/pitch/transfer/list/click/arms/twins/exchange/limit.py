"""One prediction for two frequencies, two notice dates and two purchase limits."""

from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "switch.py"))
D = S["F"]
U = S["U"]


def acquire(pr, first):
    import numpy as np
    import ctypes

    meter = run_path(str(HERE / "acquire.py"))["S"]["M"]

    def stop(r, idx, u):
        ids = {v: int(idx[v]) for v in U}
        h = ids[u]
        cp = meter["clone"](r, ids, space=1000, roster=U)
        cp.front = np.pad(cp.front, ((0, 0), (0, 1000)))
        lab = meter["Lab"](cp, ids)
        request = np.array([h], dtype=np.int32)
        at = len(cp.words(h))
        for count in range(1000):
            rc = lab.engine.mounted(
                ctypes.byref(lab.view),
                cp.a.sink,
                cp.a.bea,
                cp.front.shape[1],
                request.ctypes.data,
                1,
            )
            if rc == 8:
                break
            assert rc == 0
        else:
            raise AssertionError("No refusal")
        word = cp.words(h).tobytes()[at:]
        assert len(word) == count
        return [at, word.hex(), rc]

    yield from S["acquire"](pr, first, True, stop=stop)


def read():
    buf = decompress((HERE / "limit.json.gz").read_bytes())
    assert (
        sha256(buf).hexdigest()
        == "99f97d3145bf85b14fbd7ed6a03e2015ba6c331544f71d735a6b8d9c512a8c15"
    )
    return json.loads(buf)


def observe(word, news, bills, period):
    # Reports use a receipt count from the other sponsor. Local dates
    # count whole turns from issues alone.
    t = S["turns"](word)
    assert len(news) == len(t)
    assert all(x <= y for x, y in zip(news, news[1:]))
    p, q = [next(n for n, x in enumerate(news, 1) if x >= m) for m in (70, 110)]
    assert p in (71, 72, 73) and q - p == 40 and t[q - 1] - t[p - 1] == 79
    assert [x + 79 for x in t[68:73]] == list(t[108:113])
    assert S["steps"](t, 69) == period == S["steps"](t, 109)
    prices = []
    for k, (pos, book, rc) in zip((70, 110), bills, strict=True):
        assert pos == S["receipt"](word, k) and rc == 8
        issues = bytes.fromhex(book)
        assert issues and all(x == j % 3 for j, x in enumerate(issues))
        prices.append(len(issues))
    assert prices[0] - prices[1] == 197
    return [t[68:73], t[108:113], p, q, *prices]


def check():
    menu, _ = D["read"]("fresh")
    counts = {1: 0, 3: 0}
    for n, (short, longer) in enumerate(zip(S["read"]("restore"), read(), strict=True)):
        pr = bool(n // 2)
        if "--native" in sys.argv:
            assert list(acquire(pr, (40, 19)[n % 2])) == longer
        for old, row in zip(short, longer, strict=True):
            i, k, op, log, raw, front, bills = row
            opts = menu[i][3]
            assert row[:3] == old[:3] and log[:6] == old[3][:6]
            W, V = S["arm_of"](opts)
            first, mid, phase, period = S["check_row"](old, opts, True)
            b = tuple(map(bytes.fromhex, raw))
            assert front == D["R"]["C"]["reports"](pr, b)
            # Last grant now follows the intake reaching 315 instead of 291.
            u, cut, count = log[-1]
            assert u == (8 if W == 10 else 23) and count == 1
            w = b[U.index(u)]
            j = S["receipt"](w, 315)
            while j < len(w) and w[j] >= 3:
                j += 1
            assert cut == j
            w = b[U.index(W)]
            assert [S["sample"](w, W, c) for c in (18, 54, 90, 115, 138)] == [
                first,
                mid,
                phase,
                2,
                phase,
            ]
            for h, v in enumerate((40, 19)):
                short_dates = S["turns"](bytes.fromhex(old[4][U.index(v)]))
                assert [x + 63 for x in short_dates[68:73]] == list(
                    short_dates[100:105]
                )
                start, end = [
                    next(j for j, x in enumerate(old[5][h]) if x >= target)
                    for target in (70, 102)
                ]
                assert end - start == 32 and short_dates[end] - short_dates[start] == 63
                assert short_dates[68:73] == S["turns"](b[U.index(v)])[68:73]
            for h, v in enumerate((40, 19)):
                expected = period if v == (40 if W == 10 else 19) else (2,) * 4
                observe(b[U.index(v)], front[h], bills[2 * h : 2 * h + 2], expected)
            counts[phase] += 1
    assert counts == {1: 128, 3: 128}
    print(
        "256 histories. Both sponsors, 79 turns, 40 receipts, 197 fewer paid issues.",
        counts,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
