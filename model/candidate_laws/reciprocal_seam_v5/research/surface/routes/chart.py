"""Integrate signed slot comparisons and audit them against the native face hierarchy."""

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from .....reciprocal_seam_v4.openwave.row_26 import screen_inputs, screen_patch
from ...holography.receivers import stream
from .. import leaves

DEPTH = 17
C = stream.PANEL[0]
# Three contacts at C, then their reciprocal ports, in C slot order.
MOUTHS = ((10, 3, 1), (8, 0, 2))
FOUR = "bdd0c80abdbf0fa69d931b61b87f869472c2fdff1f704472bcaeb1ee1348dc1a"


@lru_cache(maxsize=1)
def inputs():
    """Bind the deposited v4 geometry by the current v5 run manifest."""
    run = stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    source = stream.decoder.__file__
    path = Path(source).parent / "receipts" / stream.SLICE

    def read(name, folder):
        pin = run["files"][stream.SLICE+"/"+name]["sha256"]
        return stream.read_verified(name, pin, folder)

    geo = read("material/geometry.json", path)
    cases = read("catalogue/central.json", stream.ROOT)
    base = int(geo["address_base"])
    if (geo["level"] != 202 or int(geo["center"]) != base+C or
            geo["core_radius"] != 13952 or geo["owners"] != run["owners"]):
        raise ValueError("Wrong central geometry")
    return base, cases


@dataclass(frozen=True)
class Mark:
    q: tuple
    sign: int
    rotation: int

    def axis(self, slot):
        return (slot+self.rotation) % 3


def descend(address, depth):
    """Three centred coordinates multiplied by three. Descend one digit at a time."""
    if depth < 0 or address < 0 or address >= 4**depth:
        raise ValueError("Outside this ancestor")
    q, sign, rotation = [0, 0, 0], 1, 0
    for bit in reversed(range(depth)):
        digit = (address >> (2*bit)) & 3
        q = [2*x for x in q]
        if digit < 3:
            q = [x+sign for x in q]
            q[(rotation+digit+1) % 3] -= 3*sign
        else:
            sign = -sign
        rotation = (rotation+min(digit, 2)) % 3
    return Mark(tuple(q), sign, rotation)


def mark(key, depth=DEPTH):
    """Names select calibrations. Their numeric differences are never used as lengths."""
    base, _ = inputs()
    owner = base+int(key)
    if owner // 4**depth != (base+C)//4**depth:
        raise ValueError("Outside the selected chart")
    return descend(owner % 4**depth, depth)


def counts(start, stop):
    """Read the three net transfers in start's slot order."""
    odd = int(start.sign != stop.sign)
    triple = []
    for j in range(3):
        t = start.axis(j)
        k, rem = divmod(start.sign*(int(stop.q[t])-int(start.q[t]))+odd, 3)
        if rem:
            raise ArithmeticError("Nonintegral transfer forecast")
        triple.append(k)
    if sum(triple) != odd:
        raise ArithmeticError("Transfer parity")
    return tuple(triple)


def displacement(key):
    return counts(mark(C), mark(key))


def gate(owner, slot, depth):
    """Independent neighbour recurrence using only child labels and native slots."""
    if depth == 0:
        return None
    parent, child = divmod(owner, 4)
    if child == 3:
        return 4*parent+(slot+1) % 3, 1
    if slot == 1:
        return 4*parent+3, (child+2) % 3
    outer = gate(parent, (child-(slot == 2)) % 3, depth-1)
    if outer is None:
        return None
    peer, back = outer
    return 4*peer+(back+(slot == 0)) % 3, 2-slot


def verify_step(start, s, end, r):
    if (start.sign != -end.sign or start.axis(s) != end.axis(r)
            or counts(start, end) != tuple(int(x == s) for x in range(3))):
        raise ArithmeticError("Failed reciprocal step")


def trace(comparisons):
    """Receivers exchange only their two slot numbers at each directed contact."""
    sign, angle = 1, 0
    total = [0, 0, 0]
    for s, r in comparisons:
        if s not in range(3) or r not in range(3):
            raise ValueError("Unknown contact slot")
        total[(angle+s) % 3] += sign
        angle = (angle+s-r) % 3
        sign *= -1
    return tuple(total), sign, angle


def subdivision(depth):
    """Test every directed internal edge and every outside slot in a whole triangle."""
    n = 4**depth
    chart = [descend(i, depth) for i in range(n)]
    exits = 0
    for i, start in enumerate(chart):
        for slot in range(3):
            out = gate(i, slot, depth)
            if out is None:
                exits += 1
                if start.q[start.axis(slot)] != 2**depth-1:
                    raise ArithmeticError("Misplaced outer slot")
            else:
                j, r = out
                if gate(j, r, depth) != (i, slot):
                    raise ArithmeticError("Missing reciprocal")
                verify_step(start, slot, chart[j], r)
    if exits != 3*2**depth or len({x.q for x in chart}) != n:
        raise ArithmeticError("Boundary or uniqueness")
    return n, exits


def spheres():
    """Check all internal and crossing slots of the twenty ancestors separately."""
    from .... import spheres as boards

    result = []
    for level in range(1, 5):
        leaves.guide(level)
        board = boards.preparation(level)
        period = 4**level
        internal = external = 0
        for i, row in enumerate(board["neighbors"]):
            face, owner = divmod(i, period)
            for s, j in enumerate(row):
                back = int(board["reverse"][i, s])
                out = gate(owner, s, level)
                if out is None:
                    if int(j)//period == face:
                        raise ArithmeticError("False exit")
                    external += 1
                else:
                    if (face*period+out[0], out[1]) != (j, back):
                        raise ArithmeticError("Wrong small-sphere neighbour")
                    internal += 1
        result.append((level, internal, external))
    return result


def central():
    """Forecast slots and ports using the three home contacts as local calibration."""
    base, cases = inputs()
    center = mark(C)
    classification = Counter()
    for entry in cases:
        i, j = entry["owners"]
        s, r = entry["slots"]
        if gate((base+i) % 4**DEPTH, s, DEPTH) != ((base+j) % 4**DEPTH, r):
            raise ArithmeticError("Wrong recorded contact")
        a, b = mark(i), mark(j)
        verify_step(a, s, b, r)
        axis = (a.axis(s)-center.rotation) % 3
        side = int(a.sign != center.sign)
        if [MOUTHS[side][axis], MOUTHS[1-side][axis]] != entry["ports"]:
            raise ArithmeticError("Port calibration failed")
        if entry["flux"] is not None:
            incoming, outgoing = entry["charges_in"], entry["charges_out"]
            if outgoing[0]-incoming[0] != entry["flux"] or sum(incoming) != sum(outgoing):
                raise ArithmeticError("Unbalanced contact")
        classification["calibration" if C in (i, j) else entry["kind"]] += 1
    return dict(classification)


def comparison_patch():
    """A separate Level 202 cut has actual mouth labels on paired positive transfers."""
    names, links, parity = screen_patch.read()
    ordered = np.array([displacement(k) for k in names])
    start = int(np.searchsorted(names, C))
    if names[start] != C or not np.array_equal(ordered.sum(axis=1), parity):
        raise ArithmeticError("Parity disagreement")
    # Stored order is (3,1,10) at C and (0,2,8) in the opposite part.
    i, axis = np.where(links >= 0)
    j = links[i, axis]
    target = np.eye(3, dtype=int)[(axis+1) % 3]*(1-2*parity[i, None].astype(int))
    if not np.array_equal(ordered[j]-ordered[i], target):
        raise ArithmeticError("Detector direction differs from native lift")
    survey = screen_inputs.read()
    legs = np.array(survey["routes"])
    at = np.searchsorted(names, legs[:, 0])
    if not np.array_equal(names[at], legs[:, 0]):
        raise ArithmeticError("Missing calibration report")
    # The earlier observer starts one edge from C with opposite polarity.
    if not np.array_equal(ordered[at][:, [1, 2, 0]]+legs[:, 1:],
                          np.tile([0, 0, 1], (len(at), 1))):
        raise ArithmeticError("Signed route does not match the independent integration")
    return len(names), len(i)//2, len(at)


if __name__ == "__main__":
    print(central(), spheres(), subdivision(6))
    print(comparison_patch())
    print([(k, displacement(k)) for k in stream.PANEL])
