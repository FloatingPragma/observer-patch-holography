"""Receipt-only reconstruction and dimension witnesses for a reversible clock."""

from collections import Counter
from fractions import Fraction
from math import cos, gcd, log, pi
from pathlib import Path
from runpy import run_path

T = run_path(str(Path(__file__).with_name("trains.py")))
SIZE, TRAIN = 2620, 900


def payers(row, u):
    """Use only the ordered identities of the senders. Ignore all issues."""
    order = row["contacts"][str(u)][1]
    incoming = tuple(order[b % 8-3] for b in bytes.fromhex(row["words"][str(u)])
                     if 3 <= b % 8 < 6)
    assert len(incoming) >= SIZE
    return incoming[-SIZE:]


def window(cycle):
    """Shortest trailing payer word that locates the next letter in this cycle."""
    c = len(cycle)
    for n in range(1, c+1):
        lookup = {(cycle*2)[i+c-n:i+c]: i for i in range(c)}
        if len(lookup) == c:
            # One less really can lose even the prediction of the next payer.
            short = {key[1:]: cycle[i] for key, i in lookup.items()}
            assert any(short[key[1:]] != cycle[i] for key, i in lookup.items())
            return n, lookup
    raise ValueError("The training cycle is not primitive.")


def read(word):
    prefix = word[:TRAIN]
    c = next(k for k in range(1, TRAIN//2+1) if prefix[k:] == prefix[:-k])
    cycle = prefix[:c]
    size, lookup = window(cycle)
    recovered = []
    for i in range(TRAIN, len(word)):
        at = lookup[word[i-size:i]]
        assert cycle[at] == word[i]
        recovered.append(at)
    # Ordinals enter the score only.
    assert recovered == [i % c for i in range(TRAIN, len(word))]
    return cycle, size, len(recovered)


def distinguishing_lags(word, d, dial):
    """Exhibit unequal reports for every separation below 2d other than d."""
    assert len(word) >= 2*d
    witnesses = {}
    for h in range(1, 2*d):
        if dial and h % 3:
            witnesses[h] = 0
            continue
        i = next((i for i in range(len(word)-h) if word[i] != word[i+h]), None)
        if i is not None:
            witnesses[h] = i
    return witnesses


def tag_control(row, u, d):
    """Compare tag receipts on returning to the same payer phase and sector."""
    raw = bytes.fromhex(row["words"][str(u)])
    mask = tuple(b >> 3 for b in raw if 3 <= b % 8 < 6)[-SIZE:]
    assert len(mask) == SIZE and mask[0] != 31 and mask[-1] == 31
    assert all(mask[h:] != mask[:-h] for h in range(1, SIZE))
    # A single retained bit suffices to separate every nonzero lag too.
    first = mask.index(31)
    assert 0 < first < d and all(b == 31 for b in mask[d:])
    return sum(a != b for a, b in zip(mask, mask[d:])), first


def extension(cycle):
    """A supplied two-level probe. No turn of this probe is in the archive."""
    top, second, _ = sorted(Counter(cycle).values(), reverse=True)
    ratio = Fraction(second, top-second)
    angle = pi*len(cycle)*log(float(ratio))/log(3)
    return ratio, cos(angle)**2


def check():
    results = []
    for row in T["rows"]():
        for u in (197, 774):
            word = payers(row, u)
            cycle, size, count = read(word)
            c = len(cycle)
            assert gcd(c, 3) == 1
            for dial, d in ((False, c), (True, 3*c)):
                found = distinguishing_lags(word, d, dial)
                assert set(found) == set(range(1, 2*d))-{d}
                for lag, i in found.items():
                    assert word[i] != word[i+lag] or (dial and lag % 3)
            # Exponents times C, in units of log(3), for the product reference.
            # At the supplied credit time they give every root of order 3C.
            assert {(3*a+c*k) % (3*c) for a in range(c) for k in range(3)} == set(range(3*c))
            results.append((row["reverse"], u, c, size, count, *tag_control(row, u, 3*c),
                            *extension(cycle)))
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for result in check():
        print(*result)
