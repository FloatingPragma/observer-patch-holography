"""Match three books and read four phases without service indices."""

from cmath import exp, phase, pi
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import groupby
import json
from math import lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
PIN = "814633c83718e51dbdbaf72cb0770fa96e14412f39a9ebd7bb71d0f2481384c3"
BASE, HOLD = 440, 500


def rows():
    raw = (HERE / "branches.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    data = json.loads(gzip.decompress(raw))
    assert [(r["straight"], r["reverse"]) for r in data] == [
        (s, r) for s in (False, True) for r in (False, True)]
    return data


def blocks(row, u):
    near, order = row["contacts"][str(u)]
    raw = bytes.fromhex(row["words"][str(u)])
    for incoming, group in groupby(raw, key=lambda x: x % 8 >= 3):
        slots = order if incoming else near
        yield incoming, [(slots[(x % 8) % 3], x >> 3) for x in group]


def signals(row):
    """Match the two tickets from 527 to the intakes containing them."""
    lines = [[] for _ in range(4)]
    sent = []
    home = blocks(row, 527)
    for _ in range(990):
        incoming, payments = next(home)
        outgoing, issues = next(home)
        assert incoming and not outgoing
        assert len(issues) == 3 and set(dict(issues)) == {520, 522, 524}
        assert len(dict(payments)) == len(payments) and 522 in dict(payments)
        sent.append(dict(issues))
        for index, v in enumerate((520, 524)):
            lines[index].append(int(v not in dict(payments)))
    for i, (u, source) in enumerate(((520, 273), (524, 275))):
        for incoming, payments in blocks(row, u):
            if not incoming:
                continue
            got = dict(payments)
            assert len(got) == len(payments) and 527 in got
            line = lines[i+2]
            assert got[527] == sent[len(line)][u]
            line.append(int(source not in got))
            if len(line) == len(sent):
                break
        assert len(line) == len(sent)
    return lines


def rates(d, branches):
    """p[i]/p[i-1] from the far boundary, then the first two means."""
    tail = F(0)
    for i in range(d, 1, -1):
        diagonal = F(8, 3) if branches and i % 2 else 3
        tail = 1/(diagonal-tail)
    first = 1/(3-tail)
    return first, first*tail


def phases(word, period, rate):
    """Decode the window displacement from the complex line alone."""
    anchor = word[BASE-period:BASE]
    assert sum(anchor) == period*rate
    step = rate.denominator
    inverse = {j*rate.numerator % step: j for j in range(step)}
    weights = [exp(-2j*pi*float(k*rate % 1)) for k in range(period)]

    def line(window):
        return sum(a*z for a, z in zip(window, weights))

    start = line(anchor)
    assert abs(start) > 1e-6
    residues = []
    for stop in range(BASE+1, BASE+HOLD+1):
        ratio = line(word[stop-period:stop])/start
        bin_index = round(phase(ratio)*step/(2*pi)) % step
        assert abs(ratio-exp(2j*pi*bin_index/step)) < 1e-10
        residues.append(inverse[bin_index])
    errors = sum(x != anchor[i % period] for i, x in enumerate(word[BASE:BASE+HOLD]))
    return residues, errors, abs(start)


def combine(first, second, a, b):
    """Pair lookup does not receive the ordinal of either scored report."""
    repeat = lcm(a, b)
    indices = {(i % a, i % b): i for i in range(repeat)}
    guesses = [indices[x, y] for x, y in zip(first, second)]
    assert len(guesses) == HOLD
    assert guesses == [j % repeat for j in range(1, HOLD+1)]
    return repeat, sum(j != g for j, g in enumerate(guesses, 1))


def check(row):
    first, second = rates(5, False)
    outer, inner = rates(5, not row["straight"])
    periods = (144, 144 if row["straight"] else 321)*2
    frequencies = second, inner, first, outer
    outputs = [phases(w, p, f) for w, p, f in zip(signals(row), periods, frequencies)]
    pairs = [combine(outputs[i][0], outputs[i+1][0], frequencies[i].denominator,
                     frequencies[i+1].denominator) for i in (0, 2)]
    return pairs, tuple(y for _, y, _ in outputs), tuple(z for _, _, z in outputs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for row in rows():
        print(row["straight"], row["reverse"], check(row))
