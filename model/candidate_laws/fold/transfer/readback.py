"""Check a three-home appointment from its signed seam sequence alone."""

from ..relay import AB, BC


def recover(reports):
    stream = iter(reports)

    def read(key):
        seam, sign = next(stream)
        if seam != key or sign not in (-1, 1):
            raise ValueError("Unexpected report")
        return sign

    totals = []
    correction = 1
    for target in (1, -1):
        turns = 0
        length = 0
        while read(BC) * read(BC) == target:
            length += 1
            while True:
                j = 0
                capacity = 1
                while capacity < length:
                    j = 2 * j + (read(BC) > 0)
                    capacity *= 2
                if j < length:
                    break
            turns += int(j == 0)
            read(AB)
            correction *= read(AB)
        totals.extend((length, turns))
    outcome = correction * read(AB)
    if next(stream, None) is not None:
        raise ValueError("Reports after terminal question")
    return outcome, tuple(totals)
