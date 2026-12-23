"""Direct book and name checks. The exhaustive calculation is in certificate.py."""

import json
from collections import Counter
from fractions import Fraction as F

from .. import bell, memory
from .certificate import HELPER, IDENTITY, WEAK, programs


def test_support_and_exchange_counts():
    tape = json.loads(bell.TAPE.read_bytes())
    assert tape["source"] == bell.ARCHIVE
    counts = Counter()
    for seed, expected in (("321", (3, 2)), ("881", (1, 2))):
        run = tape["traces"][seed + "/signed"]
        trial = bytes.fromhex(run["ZX10"])
        # Preparatory ++ + - ++, then X1 negative, then Z0.
        assert (trial.count(0b11101101), trial.count(0b11101100)) == expected
        for order in ("01", "10"):
            for value in bytes.fromhex(run["ZY" + order]):
                signs = tuple(2 * int(c) - 1 for c in f"{value:08b}")
                z, y = signs[6:] if order == "01" else signs[6:][::-1]
                u = signs[4] * y
                counts[u, u * signs[0] * z] += 1
    assert counts == {(1, 1): 986, (1, -1): 248, (-1, 1): 240, (-1, -1): 62}


def test_delay_and_active_names():
    early, shifted, late = tuple(programs()["D", "XZ"])[::2]
    assert early[:7] == shifted[:7] == late[:7]
    assert early[7:9] == (HELPER, WEAK)
    assert shifted[7:9] == (WEAK, HELPER)
    assert late[7:10] == (WEAK, "XIIII", HELPER)
    state = memory.blank(len(IDENTITY))
    for q in early[:7]:
        state = memory.check(state, q, 1)
    assert memory.reading(state, WEAK) == memory.reading(state, HELPER) == 0
    after = memory.check(state, WEAK, 1)
    assert memory.reading(after, HELPER) == F(64, 125)
    assert memory.reading(after, "XIIII") == F(4, 5)
    for sign in (1, -1):
        tag = memory.check(state, HELPER, sign)
        other = memory.check(after, "XIIII", sign)
        assert memory.reading(tag, WEAK) == memory.reading(other, HELPER) == sign * F(16, 25)
