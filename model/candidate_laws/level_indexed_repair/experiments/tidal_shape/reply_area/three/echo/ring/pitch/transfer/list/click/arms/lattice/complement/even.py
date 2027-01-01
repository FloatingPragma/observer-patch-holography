"""Even-lag test of a stationary reversible description on the two measured sweeps."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "cadence.py"))
D = run_path(str(HERE / "independent.py"))["det"]
FREQ = (12, 21, 21, 26)
LAGS = (2, 12, 14)


def load(m):
    # Read the sponsor records directly. Each pair of priorities is one
    # sponsor history. Trace the two clocks through the same reports as before.
    panels = {False: [], True: []}
    names = set()
    if m == 64:
        raw = decompress((HERE / "books.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == G["U"]["SHA"]["books"]
        for pr, _, _, words in json.loads(raw):
            names.add((words[0], words[-1]))
            panels[pr].append(G["B"]["readings"](tuple(map(bytes.fromhex, words)))[26:])
    else:
        raw = decompress((HERE / f"shift{m}.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == G["DIGEST"][m]
        G["V"]["tune"](m)
        for pr, _, _, r, front in json.loads(raw):
            names.add((r[0], r[-1], tuple(front[0]), tuple(front[1])))
            x, y = (
                bytes(G["C"]["payer"](bytes.fromhex(r[i]), f))
                for i, f in ((0, 0), (7, 1))
            )
            reports = []
            for w, peer in zip((x, y), reversed(front), strict=True):
                turns = [j + 1 for j, b in enumerate(w) if b]
                if len(peer) > len(turns):
                    turns.insert(0, 0)
                reports.append(
                    [
                        (t, k, v)
                        for k, (t, v) in enumerate(zip(turns, peer, strict=True), 1)
                    ]
                )
            (_, a, b, t, u), _ = G["compare"]((x, y), reports)
            panels[pr].append(
                tuple(
                    G["short"](x, t + j * a) + 2 * G["short"](y, u + j * b)
                    for j in range(26, 100)
                )
            )
    assert panels[False] == panels[True] and len(names) == len(panels[False]) == 80
    return panels[False]


def check(rows, m, off):
    seq = [w[off::2] for w in rows]
    assert all(len(w) == 37 for w in seq)
    assert all(Counter(x) == dict(enumerate(FREQ)) for x in zip(*seq, strict=True))
    pairs = Counter()
    for k in LAGS:
        pairs.update((a, b) for w in seq for a, b in zip(w, w[k:]))
    n = sum(37 - k for k in LAGS)
    assert n == 83 and pairs.total() == 80 * n
    matrix = [
        [80 * (pairs[i, j] + pairs[j, i]) - 2 * n * FREQ[i] * FREQ[j] for j in range(4)]
        for i in range(4)
    ]
    assert all(sum(row) == 0 for row in matrix)
    minors = tuple(D(matrix, j) for j in (1, 2, 3))
    assert minors[0] < 0 < minors[1] and minors[2] < 0

    def moment(k):
        def v(a):
            return 40 * int(a in (1, 2)) - 21

        return Fraction(
            sum(v(x) * v(y) for w in seq for x, y in zip(w, w[k:])), 80 * (37 - k) * 399
        )

    if not off:
        assert [moment(k) for k in (1, 2, 3)] == [
            Fraction(391, 3591),
            Fraction(-439, 2793),
            Fraction(-89, 2261),
        ]
    print(m, off, minors, moment(2))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for m in (64, 59, 83):
        rows = load(m)
        for off in (0, 1):
            check(rows, m, off)
