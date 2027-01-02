"""Between two P receipts, check the sign, the deadline and the complete payment pages."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "read.py"))
A = M["A"]
FILE = HERE / "between.json.gz"
SHA = "49ce83da1c88627e45c846266edad749f08e1a20e9c861fb34c86b573f4f2c07"


def windows():
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == SHA
    mid = iter(json.loads(raw))
    start = M["load"]("FILE", M["FIRST"])
    end = M["load"]("LATER", M["NEXT"])
    for n, scan, key, _, marks in A["openings"]():
        _, readers, rings, chart, _ = A["Q"]["LAB"]["layout"](n)
        u, _, p, s = readers[1]
        for k in range(1, len(marks) + 1):
            control = next(start)
            assert control[:4] == [n, scan, key, k]
            prior = control[4][-1]
            for d in (0, 1):
                if k + d + 1 > len(marks):
                    continue
                a, b = next(mid), next(end)
                assert a[:5] == [n, scan, key, k, d] and b[:5] == [
                    n,
                    scan,
                    key,
                    k,
                    d + 1,
                ]
                step, history = a[5:]
                M["verify_frames"](history, chart, None, None)
                # Audit what reached middle U when the two grants were made.
                assert history[:step] == control[4][1][:step] == b[-1][:step]
                cues = [
                    (i, chart[u][1][op % 8 - 3])
                    for i, line in enumerate(history[:step], 1)
                    for op in bytes.fromhex(line.get(str(u), ""))
                    if op % 8 >= 3 and chart[u][1][op % 8 - 3] in (p, s)
                ]
                assert [v for _, v in cues] == [s, p] * d + [s] and cues[-1][0] == step
                assert 0 < step < b[5] < 40
                x, c = rings[2][2], rings[2][1]
                out = chart[x][0].index(c)
                cues = [
                    i
                    for i, line in enumerate(history[:step], 1)
                    for op in bytes.fromhex(line.get(str(x), ""))
                    if op % 8 == out
                ]
                assert len(cues) == d + 1 and cues[-1] == step - 1
                yield n, scan, key, k, d, chart, rings, (prior, history, b[-1])
                prior = b[-1]
    assert next(end, None) is next(mid, None) is next(start, None) is None


def bills(history, chart, c, j):
    runs = [
        (inc, tuple(op % 8 for op in ops))
        for inc, ops in groupby(M["word"](history, c), lambda code: code % 8 >= 3)
    ]
    incoming = [i for i, (inc, _) in enumerate(runs) if inc]
    if len(incoming) <= j + 1:
        return (), ()
    return tuple(
        tuple(chart[c][0][s] for s in runs[pos + 1][1])
        for pos in incoming[j - 1 : j + 1]
    )


def check():
    parts = {}
    stats = Counter()
    for n, scan, key, k, d, chart, rings, trials in windows():
        u, c, det, w, _, _, b, _ = rings[0]
        m = {"-": 0, "f": 1, "o": 1, "b": 2}[key[1]]
        left, r = [int(p == "o") ^ int(k % 2 == 0) for p in key[::2]]
        bit = r ^ (d % 2)
        h = 5 - m + d
        answers = [M["groups"](M["word"](x, det), chart[det][1])[:10] for x in trials]
        a, z, t = answers
        assert [a, t] == [
            M["expected"](rings, (left, r), key[1], lag)[:10] for lag in (d, d + 1)
        ]
        assert z == M["expected"](rings, (left, d), key[1], d)[:10]
        assert (z == t) == (z == a) == (not bit)
        assert [sum(len(g) == 3 for g in ans) for ans in (a, z, t)] == [
            h - bit,
            h,
            h + bit,
        ]
        assert (trials[0] == trials[1]) == (not bit)
        for i, trial in enumerate(trials):
            first, second = bills(trial, chart, c, 2 * h)
            assert first == ((det, b) if bit and i == 0 else (det,))
            assert first + second == (det, b, u)
        stats[n, bit] += 1
        p = parts.setdefault((n, scan, key[:2], k, d), {})
        assert bit not in p
        p[bit] = trials[1]
        if len(p) == 2:
            changed = {v for v in chart if M["word"](p[0], v) != M["word"](p[1], v)}
            assert changed == set(rings[2])
    assert len(parts) == 224 and stats == {
        (202, 0): 144,
        (202, 1): 144,
        (5, 0): 80,
        (5, 1): 80,
    }
    print(
        "Next P forecast 224/448. Intervening count 448/448. C deadlines and totals 448/448."
    )
    print("Only the seven right sites change on all 224 matched pairs at S.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
