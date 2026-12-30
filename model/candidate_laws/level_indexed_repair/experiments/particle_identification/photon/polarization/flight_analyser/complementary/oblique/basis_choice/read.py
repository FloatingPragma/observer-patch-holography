"""Compare two unpolarized source mixtures on actual catch and witness tickets."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
OPTICAL = run_path(str(HERE.parent / "read.py"))
REFERENCES = OPTICAL["PAIRS"]
MARKS = OPTICAL["MASKS"]


def pool(pole, sign, values, bias):
    """Probability of each archived exposure in one prepared pole."""
    result = {}
    for mark, (z, x, y) in values.items():
        if (z, x, y)[pole] != sign:
            continue
        tilt = (bias, -bias, 0)[pole]
        result[mark] = (1 + tilt * z * x * y) / 4
    assert len(result) == 4 and sum(result.values()) == 1
    return result


def unpolarized(plus, minus):
    return {s: (plus.get(s, 0) + minus.get(s, 0)) / 2 for s in MARKS}


def expectation(ensemble, response):
    return sum(p * response[s] for s, p in ensemble.items())


def distance(first, second):
    return (
        sum(
            abs(first.get(s, 0) - second.get(s, 0))
            for s in first.keys() | second.keys()
        )
        / 2
    )


def observed(source, word):
    histogram = Counter()
    for mark, p in source.items():
        histogram[word[mark]] += p
    return histogram


def score(values, catch, witnesses, bias):
    poles = {
        (axis, sign): pool(axis, sign, values, bias)
        for axis in range(3)
        for sign in (1, -1)
    }
    bases = [unpolarized(poles[axis, 1], poles[axis, -1]) for axis in (0, 1)]
    for (axis, sign), source in poles.items():
        for test in range(3):
            response = {s: bits[test] for s, bits in values.items()}
            assert expectation(source, response) == (sign if axis == test else 0)

    # Decode the two candidate oblique outcomes on the one incident word.
    # The same table applies to all six poles on each arm.
    contrasts = []
    for direction in (1, -1):
        response = {
            s: int((z if z == direction * x else x * y) > 0)
            for s, (z, x, y) in values.items()
        }
        raw = {key: expectation(source, response) for key, source in poles.items()}
        for (axis, sign), probability in raw.items():
            projection = (1, direction, 0)[axis] * sign
            assert probability == (2 + projection * (1 + bias)) / 4
        contrasts.append(raw[0, 1] - raw[0, -1] + direction * (raw[1, 1] - raw[1, -1]))

    # The optimal binary decision on the actual downstream word includes every trial.
    catch_tv = distance(*(observed(b, catch) for b in bases))
    assert contrasts == [1 + bias, 1 + bias]
    assert sum(contrasts) == 2 + 2 * catch_tv
    assert catch_tv == bias
    single = {s: int((word >> 3).bit_count() == 1) for s, word in catch.items()}
    assert [expectation(b, single) for b in bases] == [(1 + bias) / 2, (1 - bias) / 2]
    for forwarded in witnesses:
        # A fixed reference occupies two of the four mark positions on the later receipt.
        assert distance(*(observed(b, forwarded) for b in bases)) == bias / 2
    return (3 + bias) / 4, (1 + catch_tv) / 2, (1 + bias / 2) / 2


def main():
    load = OPTICAL["load"]
    data = load(HERE.parent / "books.json.gz")["flights"]
    original = load(HERE.parents[1] / "books.json.gz")
    layouts = json.loads((HERE.parents[1] / "layouts.json").read_text())
    assert set(data) == {f"{level}/{shot}" for level in (1, 202) for shot in (22, 152)}
    for key, runs in sorted(data.items()):
        level, shot = map(int, key.split("/"))
        chart = original[key]["chart"]
        layout = layouts[key]
        votes, catches = OPTICAL["inspect"](level, shot, runs, original[key], layout)
        catch = {s: catches[s, 3] for s in MARKS}
        values = {s: tuple(2 * votes[s, f] - 1 for f in REFERENCES[::2]) for s in MARKS}
        # The reference and arrival door are fixed. One science ticket identifies the mark.
        assert all(catch[s] >> 3 == s for s in MARKS)
        assert all(
            (z * x * y == 1) == (s.bit_count() == 1) for s, (z, x, y) in values.items()
        )
        witness = layout["witness"]
        received = []
        for f in REFERENCES:
            words = {}
            for s in MARKS:
                whole = OPTICAL["DECODE"](runs[f"{s}/{f}/1"]["books"], chart)
                (event,) = whole[witness]
                assert event[:4] == (1, layout["routes"][0][1][-1], s | f, 1)
                words[s] = event[-1]
            received.append(words)
        assert score(values, catch, received, Q(0)) == (Q(3, 4), Q(1, 2), Q(1, 2))
        rates = score(values, catch, received, Q(29, 70))
        assert rates == (Q(239, 280), Q(99, 140), Q(169, 280))
        print(
            key,
            "angular pass, catcher and witness basis scores:",
            *(str(r) for r in rates),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
