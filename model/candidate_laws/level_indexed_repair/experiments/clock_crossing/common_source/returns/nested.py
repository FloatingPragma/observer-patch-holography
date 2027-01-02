"""Verify the opposing enclosures with the two registered readers alone."""

from bisect import bisect_right
from fractions import Fraction
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "books.py"))
M = run_path(str(HERE / "marks.py"))
C = run_path(str(HERE / "bands.py"))
WITNESSES = {
    63449: ((66, 73), (240, 263, 264, 241), (266, 243, 244, 267)),
    63450: ((138, 109), (54, 66, 68, 55), (57, 48, 50, 58)),
}


def word(tape, credit):
    cuts = [i for i, x in enumerate(tape) if x % 8 >= 3]
    assert cuts[credit-1] >= 5 and cuts[credit]-cuts[credit-1] == 2
    return tape[cuts[credit-1]-5:cuts[credit]+1]


def paired(a, b, x, y, witness, expected):
    """The pair gets only its own reports and payment bytes."""
    assert C["valid"](a, b)
    for p, q, tape, other, left, right in (
            (a, b, x, y, witness[1], witness[2]),
            (b, a, y, x, witness[2], witness[1])):
        start, first, last, end = left
        assert end == start+1 and last > first
        assert q[first-1] == start and p[end-1] == last
        again = right[1]
        assert start != again and start % 3 == again % 3
        assert word(tape, start) == word(tape, again)
        assert word(other, first) == word(other, right[0])
    (u, w), (v, z) = C["biggest"](a, b), C["biggest"](b, a)
    assert (u, v) == expected
    # Keep A uniform at p. Give B floor q, where u=p/q.
    p, q = u.numerator, u.denominator
    assert (v*p).denominator == 1
    for extra in (0, 1):
        first = [(p*100, p*100)]*(len(a)-1)
        second = [(q*100-extra, int(v*p)*100+extra)]*(len(b)-1)
        assert C["fits"](a, b, first, second) == bool(extra)
        dates = C["dates"](a, b, first, second)
        assert (dates is not None) == bool(extra)
        if dates:
            times = dates[:len(a)], dates[len(a):]
            for t, peer, marks, bounds in ((times[0], times[1], a, first),
                                           (times[1], times[0], b, second)):
                assert all(not j or peer[j-1] < t[i] for i, j in enumerate(marks))
                assert all(lo <= s-r <= hi for (lo, hi), r, s in
                           zip(bounds, t[:-1], t[1:], strict=True))
    return u*v, w, z


def check():
    cases = B["load"]()[8:]
    expected = [(Fraction(3, 2), 1), (2, 1), (2, 2), (2, 2)]
    total = 0
    for d, r, ratios in zip(cases, B["read"]("nested"), expected, strict=True):
        seed = d["options"]["seed"]
        witness = WITNESSES[seed]
        u, v = witness[0]
        assert r["seed"] == seed and r["readers"] == [u, v]
        a, b = r["reports"]
        x, y = (bytes.fromhex(d["tape"][i]) for i in (u, v))
        result = paired(a, b, x, y, witness, ratios)
        # Separate full-network audit. Neither the rank nor any third
        # reader's tape is available to the preceding comparison.
        books = B["records"](d)
        # Repeat on group closes and retain only complete peer groups.
        ac, bc = ([i for i, _ in books[w][0]] for w in (u, v))
        x = [bisect_right(bc, a[i-1]) for i in ac]
        y = [bisect_right(ac, b[i-1]) for i in bc]
        assert C["valid"](x, y)
        assert (C["biggest"](x, y)[0], C["biggest"](y, x)[0]) == (
            (Fraction(3, 2), Fraction(7, 5)) if seed == 63449 else (2, 2))
        assert a == M["prior"](books, v, u) and b == M["prior"](books, u, v)
        total += len(a)+len(b)
        print(seed, d["options"]["reverse_priority"], *result)
    assert total == 1320
    print("foreign credits", total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
