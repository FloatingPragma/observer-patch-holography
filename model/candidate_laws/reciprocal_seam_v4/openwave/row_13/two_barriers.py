"""Interval certificate for a two-end test of the three-charge release."""

import json
from math import isqrt
from pathlib import Path

from flint import arb, ctx

from . import triple_packet as packet

OUT = Path(__file__).with_suffix(".json")
S, R, BAND = 127, 194, 80
UNIT = 10**36


def template(b, times):
    """Outward ceiling of the translated column probabilities, per offset."""
    v, err = packet.mode(b, 145, 221, times)
    assert err < arb("2e-22")
    for d in range(1, 291):
        assert abs(2 * (arb(7) * d * b / 216).sin()) > arb(".014")
    return [int((abs(z) ** 2 * UNIT).upper().ceil().unique_fmpz()) for z in v]


def diagonals(v, cut):
    # T and P retain centres <=cut and >cut respectively.
    return tuple(
        {
            x: sum(w for i, w in enumerate(v) if (x + 145 - i > cut) == high)
            for x in range(-218, 230)
        }
        for high in [False, True]
    )


def drift(k, tx, px, tz, pz):
    """Cheap compression: collision norm squared + twice its product with the rest."""
    left = k < 140
    if left:
        # Left encounter at k,k+1. Either LC or CL can output LCC.
        lo = -((11 + BAND - 16 * k) // 9)
        m = (px[k] + px[k + 1]) * min(
            UNIT, sum(tz[z] for z in range(max(lo, k + 2), 229))
        )
    else:
        # Only LCC can have a cheap collision, with both C on the active link.
        lo = -((BAND - 20 * k - 9) // 27)
        m = (pz[k] + pz[k + 1]) * min(UNIT, sum(tx[x] for x in range(lo, k)))
    # HS bound on P_x T_z or T_x P_z restricted to remaining LCC
    # inputs. Keep the two middle positions in separate blocks.
    a, b = (px, tz) if left else (tx, pz)
    other = 0
    for y in (k, k + 1):
        count = 0
        for x in range(-217, k):
            first = max(y + 1 if left else k + 2, -((11 * y + BAND - 27 * x) // 9))
            last = min(228, (27 * x - 11 * y + BAND) // 9)
            count += a[x] * sum(b[z] for z in range(first, last + 1))
        other = max(other, count)
    return m + 2 * (isqrt(m * other) + 1)


def receipt():
    holders, times, manifest = packet.work_order.chart()
    with ctx.workdps(280):
        tx, px = diagonals(template(-27, times), S)
        tz, pz = diagonals(template(9, times), R)
        tl, pl = diagonals(template(-15, times), R)
    by_link = {k: drift(k, tx, px, tz, pz) for k in range(70, 228)}
    # Exceptional links, at either side of the two high-cost strips.
    tail = max(px[69] + px[70], pz[139] + pz[140], pl[139] + pl[140])
    wall = max(tz[228] + tz[229], tl[228] + tl[229])
    end = max(sum(t[j] for j in range(214, 229)) for t in (tz, tl))
    reverse = sum(px[j] for j in range(-217, 108)) + max(
        sum(t[j] for j in range(-217, 175)) for t in (pz, pl)
    )
    assert max(px[0], pz[1], pl[1], tz[225]) < UNIT // 10**9

    def up(v, unit):
        return (10**12 * v + unit - 1) // unit

    return dict(
        manifest=manifest,
        cutoffs=[S, R],
        band=BAND,
        holders={
            str(i): holders[i] for i in [220, 221, 222, 291, 346, 347, 435, 446, 449]
        },
        upper_trillionths=dict(
            cheap_left=up(max(by_link[k] for k in range(70, 140)), UNIT**2),
            cheap_right=up(max(by_link[k] for k in range(140, 228)), UNIT**2),
            bypass_amplitude=up(isqrt(tail) + 1, 10**18),
            wall_amplitude=up(isqrt(wall) + 1, 10**18),
            reverse_amplitude=up(isqrt(reverse) + 1, 10**18),
            terminal_amplitude=up(isqrt(end) + 1, 10**18),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
