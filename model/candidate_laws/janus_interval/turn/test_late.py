"""An exhaustive comparison of late signals and full paired controls."""

from itertools import product
import json

from ...janus_carry.trial import neighbours
from . import late
from .test_transfer import census


def classify():
    near = neighbours(1)
    profiles = set()
    for x in census(1)[2]:
        profiles.add(tuple(late.profile(near, [(x >> i) & 1 for i in range(80)])))

    # Each lane compares two relays on the same opening, from the same home.
    pairs = []
    for h in range(80):
        _, short, long = late.rings(near, h)
        pairs.extend((h, a, b) for a, b in product(short, long))
    width = len(pairs)
    repeat = sum(1 << (width*i) for i in range(len(profiles)))
    k = [sum(v << (width*i) for i, v in enumerate(bits))*((1 << width)-1)
         for bits in zip(*sorted(profiles), strict=True)]

    def masks(groups):
        pattern = [0]*80
        for lane, group in enumerate(groups):
            for i in group:
                pattern[i] |= 1 << lane
        return [v*repeat for v in pattern]

    send, short, long = [masks((pair[j],) for pair in pairs) for j in range(3)]
    see = masks(near[h] for h, _, _ in pairs)
    results = {}
    for start in range(1, 7):
        a = late.responses(near, k, send, short, start, 2)
        b = late.responses(near, k, send, long, start, 3)
        common = (1 << (width*len(profiles)))-1
        counts = []
        for t in range(start+6, 13):
            for i, visible in enumerate(see):
                common &= ~(visible & (a[t-1][i] ^ b[t-1][i]))
            counts.append(common.bit_count())
        results[start] = counts
    return width, len(profiles), results


def test_last_start():
    assert classify() == (3960, 16, {
        1: [15360, 6720, 960, 240, 0, 0],
        2: [15360, 7680, 3840, 360, 0],
        3: [15360, 6720, 960, 240],
        4: [15360, 7680, 3840],
        5: [15360, 6720],
        6: [15360],
    })


def test_late():
    result = late.collect()
    assert result == json.loads(late.RECORD.read_text(encoding="utf-8"))
    assert len(result["rows"]) == 10
    for case, start, identical, short, long in result["rows"]:
        ties = (4, 5) if case == 0 else (3, 5)
        assert identical == (3 if start in ties else 0)
        assert short == long == 3-identical
