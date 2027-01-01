"""An energy floor for a sharp receipt predictor, with no dimension bound."""

from itertools import accumulate, combinations, permutations
from pathlib import Path
from runpy import run_path


def witnessed_lags():
    """Only one reader's receipt ordinals and payer slots enter."""
    reader = run_path(str(Path(__file__).with_name("read.py")))
    books = 0
    for held in (False, True):
        for (level, _, _, _), mask, (a, _, _) in reader["books"](held):
            if level != 202 or mask not in reader["MASKS"]:
                continue
            word = a.payers[:27]
            assert len(word) == 27 and word[12:] == word[:-12]
            for last in (1, 2, 4):
                for triple in set(permutations((1, 1, last))):
                    times = list(accumulate(6*triple, initial=0))
                    period = times[12]
                    # Two starts differ at the same delay of zero to three triples.
                    # Include starts beyond the first cycle for every alignment.
                    lags = {
                        times[j] - times[i]
                        for i, j in combinations(range(18), 2)
                        if times[j] - times[i] < period and
                        any(word[i+k] != word[j+k] for k in (0, 3, 6, 9))
                    }
                    missing = {3, 9, 15, 21} if last == 4 else set()
                    assert lags == set(range(1, period)) - missing
            books += 1
    assert books == 24
    return books


def coefficients():
    """Hermite interpolation on the 24 nodes of one period."""
    from flint import acb, arb

    omega = acb(0, arb.pi()/12)
    roots = [(-omega*j).exp() for j in range(24)]
    values = [j - (4 if j%8 >= 4 else 0) for j in range(24)]
    slopes = [1 - {0: 12, 12: 4, 20: 8}.get(j, 0) for j in range(24)]
    assert sum(slopes) == 0 and sum(values) == 228
    for sequence in (values, slopes):
        folded = [sum(sequence[j::8]) for j in range(8)]
        assert folded[:4] == folded[4:]

    def transform(data, k):
        return sum(v*roots[(j*k)%24] for j, v in enumerate(data))/24

    for k in range(1, 24):
        if k%6 != 3:
            c = ((24-k)*transform(values, k) + transform(slopes, k)/omega)/24
            yield omega*k, 2*c


def certificate():
    """Prove x-p(x) positive off the twelve exact contacts on [0,24]."""
    from flint import arb

    terms = tuple(coefficients())
    assert sum(abs(c) for _, c in terms) < arb(221)/10
    third = sum(abs(w)**3*abs(c) for w, c in terms)
    contacts = [j for j in range(1, 24) if j%8 < 4]

    def cover(x, h, depth):
        # The endpoints are exact dyadics x and x+2h.
        if depth > 16:
            raise ArithmeticError("Unproved interval")
        t = x+h
        gap, slope, second = t-arb(19)/2, arb(1), arb(0)
        for w, c in terms:
            p = c*(w*t).exp()
            gap -= p.real
            slope -= (p*w).real
            second -= (p*w*w).real
        if gap > h*(abs(slope) + h*(abs(second)/2 + h*third/6)):
            return 1
        # The gap starts at zero and the whole interval is increasing.
        if x == 0 and slope > h*(abs(second) + h*third/2):
            return 1
        # At a double contact use strict convexity throughout the interval.
        if second > h*third and any(x == j or x+2*h == j for j in contacts):
            return 1
        return cover(x, h/2, depth+1) + cover(t, h/2, depth+1)

    return sum(cover(arb(j), arb(1)/2, 0) for j in range(24))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(witnessed_lags(), "local books. Every timing permutation checked.")
    print(certificate(), "intervals certify the energy bound.")
