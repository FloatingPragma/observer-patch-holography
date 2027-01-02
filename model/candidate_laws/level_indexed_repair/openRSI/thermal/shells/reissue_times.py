"""Which same-count relay waits can change? See REISSUE_TIMES.md."""

from gzip import decompress
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ROUNDS = HERE.parents[2] / "experiments/particle_identification/echo_comparison/rounds"
SOURCE = run_path(str(ROUNDS / "relay_waits/check.py"))
R = SOURCE["R"]
# Seeds, relay, incoming and outgoing neighbours, number of matching pairs.
# Each visit has arrival, reissue credit, destination credit, incoming and
# outgoing contact numbers, balance before receipt and full local tape window.
EXAMPLES = {
    1477: (
        25,
        2,
        30,
        86,
        (
            (2991, 2991, 2970, 1006, 998, 1, (251, 249)),
            (2994, 2994, 2973, 1007, 999, 1, (251, 249)),
        ),
    ),
    20270131: (
        48,
        97,
        55,
        33,
        (
            (2997, 2998, 2945, 1009, 1000, 1, (252, 253, 249)),
            (1754, 1755, 1752, 585, 586, 2, (252, 253, 250, 248, 249)),
        ),
    ),
}


def examples(seed, panel):
    u, payer, payee, count, visits = EXAMPLES[seed]
    table = panel["readings"]
    traces = {tuple(row[:4]): row[4:] for row in panel["traces"]}
    hits = {row[4] for row in R["scan"](table)[1]}
    arms = ([], [])
    for index, (key, *_) in enumerate(SOURCE["CASES"][seed]):
        (legs,) = [v for v in hits if (v[0][0], v[0][1], v[2][1], v[0][2]) == key]
        R["check_reports"](table, traces, legs)
        for i, leg in enumerate(legs):
            path = traces[leg][3]
            for left, right in zip(path, path[1:]):
                station, g, s, out, r = right
                assert left[3:] == [station, g]
                arms[i // 4].append((station, left[0], out, s - g, g, s, r, index))
    pairs = [
        (a, b) for a in arms[0] for b in arms[1] if a[:4] == b[:4] and a[4] != b[4]
    ]
    assert len(pairs) == count
    indices = (0, 0) if seed == 1477 else (0, 2)
    assert (
        tuple(
            (u, payer, payee, s - g, g, s, r, index)
            for index, (g, s, r, *_) in zip(indices, visits, strict=True)
        )
        in pairs
    )
    print(seed, "equal-count relay pairs", count)
    for g, s, _, _, _, balance, words in visits:
        # Consecutive receipts and the next group of issues.
        n = s - g + 1
        assert all(w // 8 == 31 for w in words)
        assert [w % 8 >= 3 for w in words] == [True] * n + [False] * (len(words) - n)
        assert 1 <= len(words) - n <= min(3, balance + n - 1)


def native(seed, panel):
    import numpy as np

    d = run_path(str(ROUNDS.parent / "check.py"))["R"]
    b = d["acquire"](seed)
    assert sha256(b.tape).hexdigest() == panel["tape"]
    u, payer, payee, _, visits = EXAMPLES[seed]
    book = d["journal"](b.a, u, b.words(u))
    target = d["journal"](b.a, payee, b.words(payee))
    code = b.words(u)
    receipts = np.flatnonzero((code & 7) >= 3)
    outgoing = np.flatnonzero((code & 7) == list(b.a.near[u]).index(payee))
    for g, s, r, i, j, balance, words in visits:
        assert book.incoming[payer][i - 1] == g
        assert book.outgoing[payee][j - 1] == s and target.incoming[u][j - 1] == r
        start = receipts[g - 1]
        assert 4 + 2 * (g - 1) - start == balance
        assert tuple(code[start : outgoing[j - 1] + 1]) == words
    print(seed, "native tape and both local windows verified")


def offsets():
    # For two different receive-to-issue boundaries the extremal rank
    # differences cover the worst possible perturbations in either direction.
    for f in (Q(1), Q(37)):
        for w1, w2 in [(Q(1), Q(1)), (Q(10**8), Q(1, 10**8)), (Q(1, 10**8), Q(10**8))]:
            e = min(f, w1, w2) / 4
            for w in (w1, w2):
                for delta in (-e, Q(0), e):
                    separation = f + w - delta
                    assert separation > f + e
                    assert separation + delta - f == w


def check(live):
    offsets()
    for seed in EXAMPLES:
        raw = decompress((ROUNDS / f"{seed}.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == R["CASES"][seed][0]
        panel = json.loads(raw)
        examples(seed, panel)
        if live:
            native(seed, panel)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit(
            "Enable assertions. --native checks the local words against service."
        )
    check(bool(sys.argv[1:]))
