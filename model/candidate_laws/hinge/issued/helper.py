"""Does the first copied sign in U change what the other hub can predict?"""

from fractions import Fraction
from itertools import product
import json
from math import prod

from .. import memory, signed_service as service
from .verify import load, local_checks

# U with home 0 asking X first. No selection on the other terminal question or reply.
SEVEN = tuple(service.block(0))[144:151]


def conditional():
    assert [cmd.query() for cmd in SEVEN] == [
        "YIIII",
        "IYIII",
        "IIIYI",
        "IXIZI",
        "IIIXI",
        "XZIII",
        "XIIII",
    ]
    for signs in product((-1, 1), repeat=6):
        state = memory.blank(5)
        for cmd, s in zip(SEVEN[:6], signs, strict=True):
            assert memory.chance(state, cmd.query()) == Fraction(1, 2)
            state = memory.check(state, cmd.query(), s)
        p = memory.chance(state, SEVEN[-1].query())
        assert p == Fraction(25 + 16 * prod(signs[1:]), 50)


def forecasts(journal):
    last = []
    for cmd, sign in service.decode(local_checks(journal)):
        if cmd.reset:
            last = []
        if len(last) == 6 and tuple(c for c, _ in last) + (cmd,) == SEVEN:
            signs = tuple(w for _, w in last)
            yield signs, prod(signs[1:]), sign
        last.append((cmd, sign))


def verify():
    conditional()
    cases, table = load()
    result = {}
    for name, case in cases.items():
        hubs = []
        for h in (0, 1):
            journal = (table[i] for i in case["pages"] if h in table[i][:2])
            hubs.append(list(forecasts(journal)))
        left, right = hubs
        assert left == right and len(left) == 1152
        if name == "321/signed":
            assert left[0][0] == (1, -1, -1, 1, 1, 1)
            assert left[12][0] == (1, -1, 1, 1, 1, 1)
        result[name] = dict(
            questions=len(left),
            hits=sum(a == b for _, a, b in left),
            inverted_hits=sum(a != b for _, a, b in left),
        )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(json.dumps(verify(), indent=2))
