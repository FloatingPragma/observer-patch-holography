"""Exact tests on worker 1's payer words. No floating-point frequency fit."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE / "read.py"))
CENSUS = run_path(str(HERE.parent / "read.py"))


def harmonic(x, k):
    # Twice the real and twice the imaginary part divided by sqrt(3).
    c = [2, 1, -1, -2, -1, 1]
    s = [0, -1, -1, 0, 1, 1]
    return tuple(sum(v * w[(k * j) % 6] for j, v in enumerate(x)) for w in (c, s))


def ratios(reference, totals):
    """Compare both quadratures to the balanced reference. Reject phase drift."""
    out = []
    for k in range(4):
        z, h = harmonic(reference, k), harmonic(totals, k)
        i = 0 if z[0] else 1
        assert z[i]
        rho = Q(h[i], 18 * z[i])
        assert all(p == 18 * rho * q for p, q in zip(h, z, strict=True))
        out.append(rho)
    return out


def cycles():
    # Recover A orbits and the meaning of the phase label from the earlier
    # independent census. No hard-coded bijection between the two archives.
    old = CENSUS
    book = old["read"](
        HERE.parent / "books.json.gz",
        "9065ee25e2dcac94db4743781686693c391eb67114f44c48a6e33f08ac09d8af",
    )
    (a, b), _ = old["census"](book)
    _, _, slots = old["roster"]()
    who = {slot + 251: v for (u, v), slot in slots.items() if u == 1}
    labels, profiles = {}, []
    start = 0
    for j in range(6):
        word = []
        x = start
        for _ in range(162):
            assert x not in labels
            labels[x] = j
            ops = bytes.fromhex(book[x][0][0][2][1])
            word.extend(who[op] for op in ops if op >= 251)
            x = a[x]
        assert x == start and len(word) == 147
        profiles.append(tuple(word))
        start = b[start]
    assert len(labels) == 972
    assert all(labels[a[x]] == labels[x] for x in labels)
    assert all(labels[b[x]] == (labels[x] + 1) % 6 for x in labels)
    return profiles


def windows(t, k):
    return {(t + t)[i : i + k] for i in range(147)}


def audit():
    rows, counts, totals = LOCAL["audit"]()
    words = cycles()
    for j, row in enumerate(rows):
        for m, record in enumerate(row):
            assert tuple(record["word"][:147]) in windows(words[(j + m) % 6], 147)
    sizes = [len(windows(z, 147)) for z in words]
    assert sizes == [147, 3, 147, 147, 147, 147]
    w = [windows(z, 41) for z in words]
    assert sum(map(len, w)) == len(set.union(*w))
    short = (10, 4, 2) * 13 + (10,)
    assert short in windows(words[1], 40) & windows(words[4], 40)
    print("Distinct rotations", sizes, "Shortest universal classification 41 receipts")

    ref = [r[2] for r in counts]
    first, control = [ratios(ref, t) for t in totals]
    assert first[1] == control[1] == Q(5, 6)
    predicted = 3 * first[1] - 2
    assert first[2] == predicted == Q(1, 2)
    assert control[2] == Q(5, 6) != predicted
    assert first == [1, Q(5, 6), Q(1, 2), Q(1, 3)]
    assert control == [1, Q(5, 6), Q(5, 6), 1]
    assert sum(ref) == 50
    mean = Q(sum(ref), 6)
    cov = []
    for series in ([18 * x for x in ref], *totals):
        cov.append(
            sum(
                (a - mean) * (Q(b, 18) - mean)
                for a, b in zip(ref, series, strict=True)
            )
            / 6
        )
    print("First and second transfer", first[1:3], control[1:3])
    print("Repeat covariance at zero, then the two one-step readings", cov)
    return cov


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    audit()
