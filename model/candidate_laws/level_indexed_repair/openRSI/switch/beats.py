"""Replay paired local marks and bound an observer's future reply dates."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path

BOOKS = Path(__file__).resolve().parents[2] / (
    "experiments/particle_identification/joint/field_probe_x/reversible_command/"
    "continuation/lattice/same_clock/peer/two_returns/coprime/books.json.gz"
)
DIGEST = "053dd99cb33181de43088078dd7339a5345ca747a248cccfc88332cb1afbb320"


def reports(lab, offset):
    """C[j] = incoming P credit at T[j]. R[j] = P credit on T's reply."""
    p, _, _, t, _ = lab["sites"]
    row = lab["runs"][str(offset)]
    chart = row["run"]["chart"]
    home, away = row["marks"]["PT"]

    def payers(site):
        word = bytes.fromhex(row["run"]["words"][str(site)])
        return [chart[str(site)][1][k - 3] for k in word if k >= 3]

    senders = payers(p)
    assert payers(t)[:96] == [p] * 96
    c = {j: away[j - 1] for j in range(25, 97)}
    assert all(a < b for a, b in zip(away[:95], away[1:96]))
    replies = [
        k for k, payer in enumerate(senders, 1) if payer == t and home[k - 1] in c
    ]
    r = {home[k - 1]: k for k in replies}
    assert len(r) == len(replies) == 24
    assert list(r) == list(range(min(r), 97, 3))
    if lab["width"] == 5:
        assert all(k == c[j] + 1 for j, k in r.items())
    else:
        assert {k - c[j] for j, k in r.items()} == {2, 3}
    return c, r


def witness(c, r, gaps, margin):
    """Check the whole interface including nonresponding receipts at T."""
    y = {25: Q(0)}
    for i in range(25, 96):
        y[i + 1] = y[i] + gaps[(i - min(r)) % len(gaps)]
    low = max(c[j] - y[j] for j in c)
    high = min(r[j] - y[j] for j in r)
    assert high - low == 2 * margin


def bounds(c, r):
    k = 46 if min(r) == 25 else 30
    assert r[k] - c[k - 5] == 8 and c[k + 19] - r[k] == 33
    assert c[k + 3] - r[k] == 5
    i = k - 21 if k == 46 else k + 3
    assert r[i + 21] - c[i] == 36
    x = 40 if k == 46 else 27
    assert c[x + 1] - r[x] == 2 and r[x + 3] - c[x + 1] == 3
    # Independent witness with unrestricted T intervals at the weak endpoint.
    y = {j: max(c[i] + (j - i) * (Q(3, 2) if j >= i else 2) for i in c) for j in c}
    assert all(y[j] <= r[j] for j in r)
    assert all(Q(3, 2) <= y[j + 1] - y[j] <= 2 for j in range(25, 96))
    for f in (Q(0), Q(1, 16)):
        a, b = Q(9, 4) + 2 * f, Q(23, 16) - f
        assert a + 2 * b == Q(41, 8)
        assert a / b == (36 + 32 * f) / (23 - 16 * f)
        witness(c, r, (a, b, b), f)


def continuations(sequences):
    """Enumerate integer responses. No nonreply marks or individual inlet bits."""
    limits = {}
    for seq in sequences:
        for j, end in enumerate(seq):
            for i, start in enumerate(seq[:j]):
                delta = end - start
                lo, hi = limits.get(j - i, (delta, delta))
                limits[j - i] = (min(lo, delta), max(hi, delta))
    low = max(Q(hi - 1, k) for k, (_, hi) in limits.items())
    high = min(Q(lo + 1, k) for k, (lo, _) in limits.items())
    if low >= high:
        return
    n, index = min((len(seq), i) for i, seq in enumerate(sequences))
    if n == 24:
        radius = min(
            Q(w * (lo + 1) - z * (hi - 1), 2 * (w + z))
            for w, (_, hi) in limits.items()
            for z, (lo, _) in limits.items()
        )
        assert radius > 0
        yield radius, tuple(tuple(seq) for seq in sequences)
        return
    seq = sequences[index]
    first = floor(max(a + (n - i) * low for i, a in enumerate(seq)))
    last = ceil(min(a + 1 + (n - i) * high for i, a in enumerate(seq))) - 1
    for k in range(first, last + 1):
        seq.append(k)
        yield from continuations(sequences)
        seq.pop()


def check():
    raw = decompress(BOOKS.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    narrow, wide = json.loads(raw)
    assert (narrow["width"], wide["width"]) == (5, 7)
    assert narrow["sites"][::3] == [7317592, 7317571]
    assert wide["sites"][::3] == [167772, 167775]
    runs = [reports(narrow, offset) for offset in (0, 1)]
    # Fit only to the first twelve reply dates in each preparation.
    forecasts = sorted(continuations([list(r.values())[:12] for _, r in runs]))
    assert len(forecasts) == 10
    uncertain = [
        (index, j)
        for index, (_, r) in enumerate(runs)
        for n, j in enumerate(r)
        if n >= 12 and len({seq[index][n] for _, seq in forecasts}) > 1
    ]
    assert uncertain == [(0, 70), (0, 73), (0, 91), (0, 94), (1, 78), (1, 81)]
    assert forecasts[-2][0] == Q(1, 30)
    assert forecasts[-1] == (Q(1, 16), tuple(tuple(r.values()) for _, r in runs))
    for offset, (c, r) in enumerate(runs):
        bounds(c, r)
        other, reply = reports(wide, 1 - offset)
        if offset == 0:
            # Same P marks at T in both placements. Different reply order.
            assert c == other and r.keys() == reply.keys()
        witness(other, reply, (Q(41, 24),), Q(5, 12))
    print("P and T | unrestricted product > 4/3 | three gaps > 36/23 | f <= 1/16")
    print("P reply credits | 18/24 forced | 24/24 for f > 1/30 | width 7 affine")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
