"""Interval witness of a clock ambiguity conditional on one delivered history."""

import json

from flint import acb_mat, arb, arb_mat, ctx
import numpy as np

from . import pulse_rate as readings
from .rate import B, link

port = readings.port
FIRST, LAST = 131, 161
RESETS = (124, 130)
N = LAST - FIRST + 1
# Retrospective numerical search. Only this rational centre is needed.
NUM = [
    -63271406014441,
    -63271406014441,
    35986198460605,
    63271406014441,
    63271406014441,
    63271406014441,
    -63271406014441,
    -16373347302815,
    -63271406014441,
    23543820724881,
    63271406014441,
    63271406014441,
    -40724262561350,
    25394428003402,
    63271406014441,
    -58649315972752,
    63271406014442,
    -2377549583990,
    -63271406014441,
    -17540683510747,
    63271406014441,
    -25188259068973,
    63271406014441,
    -63271406014441,
    2458279355713,
    -63271406014441,
    -63271406014441,
    -63271406014441,
    -63271406014441,
    -26529308543976,
    63271406014441,
]
DEN = 10**14
BITS = 512
check = link.check


def pulses():
    info, data = link.packet.load()
    edges, layout = readings.addresses(info, data)
    digest = json.loads((readings.HERE / "pulse_rate.json").read_bytes())
    check(link.packet.digest(readings.FILE) == digest["sha256"], "wrong opening pairs")
    check(
        link.receipts(info, data)["active_sha256"] == digest["active"], "wrong delivery"
    )
    with np.load(readings.FILE) as z:
        np.testing.assert_array_equal(z["edges"], edges)
        readings_at = z["opening"]
    for start, h in zip(RESETS, B, strict=True):
        check(data["sign"][start - 1, h] != 0, "no reset")
        check(not data["sign"][start : LAST - 1, h].any(), "read before end")
        check(
            not np.isin(data["words"][start : LAST - 1, h], link.SWAP).any(),
            "hand moved",
        )
        pulse = []
        for t in range(start + 1, LAST):
            for peer in data["labels"][t - 1, h]:
                i = next(
                    i
                    for i, e in enumerate(edges)
                    if h in layout.pair[e] and peer in layout.pair[e]
                )
                lo, hi = map(float, readings_at[t - 1, i])
                pulse.append(
                    (int(layout.port[edges[i]]), lo, hi, 1 if h < peer else -1)
                )
        yield start, pulse


def block(m):
    return acb_mat([[m[i, j] for j in range(3)] for i in range(3)])


def station(start, pulse, x):
    # Express the triplet in the phase frame of the doublet. Its generator
    # is (R-1)I + nn*. Restore the ordinary triplet frame at the end.
    n = acb_mat([[z] for z in port.direction(1, (1 + arb(5).sqrt()) / 2)])
    unit = acb_mat([[int(i == j) for j in range(3)] for i in range(3)])
    w = port.IM * arb.pi() / 6
    axis = (unit * ((1 + arb(5).sqrt()) / 2) + n * n.transpose()) * w
    ordinary = axis.exp()
    frame = unit
    gates = {j: block(port.generator(j)) for j in (0, 1, 5)}
    a = acb_mat(3, N + 1)
    a[0, 0] = 1
    pulse = iter(pulse)
    for t in range(start + 1, LAST + 1):
        frame = ordinary * frame
        i = t - FIRST
        if i < 0:
            a = ordinary * a
        else:
            a = (axis * (1 + x[i])).exp() * a
            derivative = axis * acb_mat([[a[k, 0]] for k in range(3)])
            for k in range(3):
                a[k, i + 1] = derivative[k, 0]
        if t == LAST:
            break
        for _ in range(3):
            j, lo, hi, sign = next(pulse)
            angle = (arb(lo) - arb(hi)) * sign / (2 * arb(3).sqrt())
            turn = (gates[j] * (port.IM * angle)).exp()
            a = turn * a
            frame = turn * frame
    check(next(pulse, None) is None, "unused pulses")
    rel = frame.conjugate().transpose() * a
    check(rel[0, 0].real > arb(99) / 100, "negative branch")
    # Unit length fixes the omitted real part at a nearby zero.
    return [
        [rel[k, j].imag if imag else rel[k, j].real for j in range(N + 1)]
        for imag, k in ((1, 0), (1, 1), (1, 2), (0, 1), (0, 2))
    ]


def certificate():
    with ctx.workprec(BITS):
        x = [arb(v) / DEN for v in NUM]
        check(len(x) == N and all(abs(v) < arb(633) / 1000 for v in x), "bad trial")
        rows = [[sum(x) + 1] + [arb(1)] * N]
        for start, pulse in pulses():
            rows.extend(station(start, pulse, x))
        residual = sum(abs(row[0]) for row in rows)
        jac = arb_mat([row[1:] for row in rows])
        at = jac.transpose()
        inverse = at * (jac * at).inv()
        budget = sum(abs(z) for z in inverse.entries())
        check(residual < arb(1) / 10**12, "residual too large")
        check(budget < 1000, "right inverse")
        # Infinity norm on 11 corrections, one-norm on 31 rate changes.
        r = arb(1) / 10**10
        slope = 4 * budget**2 * r
        check(slope < arb(1) / 1000 and residual + slope * r < r, "contraction")
        check(2 * budget * r < arb(1) / 1000, "branch")
        return dict(
            opening_sha256=link.packet.digest(readings.FILE),
            receivers=link.HOMES,
            station=B,
            reset_labels=RESETS,
            first=FIRST,
            last=LAST,
            precision=BITS,
            denominator=DEN,
            center_numerators=NUM,
            equations=len(rows),
            residual_upper_in_1e_minus16=int(
                (residual * 10**16).upper().ceil().unique_fmpz()
            ),
            right_inverse_entry_sum_upper=int(budget.upper().ceil().unique_fmpz()),
            one_norm_radius="1/10000000",
            total_change=-1,
        )


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=1))
