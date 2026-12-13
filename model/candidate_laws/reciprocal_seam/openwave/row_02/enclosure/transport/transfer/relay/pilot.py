"""Calibrate the three electric terms of the sending station with opposite writes."""

from fractions import Fraction as F
import json
from math import exp
import sympy as sp

from ......row_27.catalogue_link.geometry.transfer.gain import read as meter
from ..quiet import measure as q

A = 664
PEERS = (667, 688, 996)
# A direct exchange and its long return give a closed unit of circulation.
LOOPS = ((665, 998, 999, 996, 664, 667), (688, 644, 968, 1016, 996, 664))


def circulation(code, links, ring):
    assert abs(q.Q[code[ring[0]]] - q.Q[code[ring[1]]]) == 1

    def slot(i, j):
        return links.index(tuple(sorted((i, j))))

    way = tuple(slot(i, j) for i, j in zip(ring[1:], ring[2:] + ring[:1], strict=True))
    word = (slot(*ring[:2]),) + way + way[-2::-1]
    pulse, after, tags = q.cut.source.stroke(code, links, word)
    assert code == after and all(k == v for k, v in tags.items())
    assert q.cut.source.stroke(code, links, word[::-1])[0] == -pulse
    return word, pulse


def calibrate(geometry, code):
    links, ids, d, c, _ = geometry
    shapes = json.loads(q.cut.leak.halo.PARENT.read_bytes())["faces"]
    # Only the 61-face covariance is used for the illustrative pilot probabilities.
    # The ratio and the three-spoke difference work for a common moving background.
    local = c[:, : len(shapes)]
    k = sp.diag(*[len(group) for group in shapes])
    import numpy as np

    modes = np.array(local, float) / np.sqrt(np.array(k.diagonal(), float).ravel())
    w, v = np.linalg.eigh(modes.T @ modes)
    assert min(w) > 0 and max(w) < 12
    pulse = [circulation(code, links, r) for r in LOOPS]
    jump = d.T * sp.Matrix([q.POTENTIAL.get(i, 0) for i in ids])
    local_jump = sp.zeros(len(links), 1)
    banks = []
    for peer, loop in zip(PEERS, [0, 1, 0], strict=True):
        index = links.index((A, peer))
        word, cycle = pulse[loop]
        assert abs(cycle[index]) == 1 and not any(d * cycle)
        assert (local[:, 0:3].row_join(cycle)).rank() == 3
        if cycle[index] < 0:
            word = word[::-1]
        assert jump[index] == 1
        local_jump[index] = 1
        size = q.Q[code[peer]] - q.Q[code[A]]
        # A common displaced Gaussian with mean -1 on the three spokes.
        # The other charges can be matched on the connected remainder.
        row = modes[index] @ v
        var = float(9 * np.sum(row**2 / np.sqrt(w * (1 - w / 36))))

        def bank(g):
            pair = [
                meter.bank(meter.phasor(-1, size, sign, g, var)) for sign in (1, -1)
            ]
            gain = meter.decode(size, *pair)
            assert abs(gain - float(g)) < 1e-9
            return dict(probes=pair, estimate=round(gain, 12))

        banks.append(
            dict(
                peer=peer,
                exchange=size,
                variance=round(var, 10),
                positive_word=[list(links[i]) for i in word],
                regular=bank(F(1, 108)),
                half=bank(F(1, 216)),
            )
        )
    assert local_jump == d[ids.index(A), :].T
    assert not any(c.T * local_jump)
    bill = F(2 * q.Q[code[A]] + int(local_jump.dot(local_jump)), 36)
    assert bill == F(-1, 12)
    assert exp(-2 * float(F(4, 108)) ** 2 * 9 * 18**0.5) > 0.89
    return dict(
        banks=banks,
        bank_scale=meter.SCALE,
        local_field_difference=str(bill),
        reduced_count_angle_change=str(bill / 6),
    )
