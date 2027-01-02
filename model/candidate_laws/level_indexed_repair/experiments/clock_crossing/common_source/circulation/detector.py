"""What one station can infer at the first credit of a new block."""


def credits(word):
    return sum((c & 7) >= 3 for c in word)


def decode(own, marks, start, other, period, remote_period, first):
    """Use one station's signed tape and delivered column with fixed calibration.

    The column holds absolute credits. The only test used per block is
    whether the partner's first new mark has arrived.
    """
    if credits(own) != len(marks) or len(marks) <= start or (len(marks)-start) % period:
        raise ValueError("Incomplete block or missing reports")
    output = []
    for k, i in enumerate(range(start, len(marks), period)):
        ahead = marks[i] > other+k*remote_period
        output.append(("B" if first else "A") if ahead else ("A" if first else "B"))
    return "".join(output)


def overlap_dates(marks):
    """Size of the known receipt past on this pair, including the new receipt."""
    return [c+peer for c, peer in enumerate(marks, 1)]


def check_dates(columns):
    dates = [overlap_dates(column) for column in columns]
    for i, line in enumerate(columns):
        here, there = dates[i], dates[1-i]
        assert all(x < y for x, y in zip(here, here[1:]))
        for x, count in zip(here, line, strict=True):
            assert 0 <= count <= len(there)
            if count:
                assert there[count-1] < x
    return dates
