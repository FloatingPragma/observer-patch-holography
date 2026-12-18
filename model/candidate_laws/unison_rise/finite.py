"""Finite policy for the two-ended instrument, with exact rational bin replay."""

from fractions import Fraction
from math import isqrt
from pathlib import Path
import json


from ..unison.round_screen import series_memory as mem
from ..unison.round_screen.arc_memory import bounds
from ..unison.capacity.bound import ceilroot, exponent, upper
from . import exchange, receive


def budget():
    cap = mem.CAP
    pulse = 17 * exchange.STRENGTH
    mx, mp, vx, vp, vr = bounds(cap, mem.E, pulse)
    d = 1 << mem.QUBITS
    b = min(384, exponent(isqrt(d) - ceilroot(mx * mx + mp * mp), vx + vp + 1))
    t = min(384, exponent(mem.RADIUS - mp, vr))
    schedules = (2 * cap + 1) ** 8
    reports = cap * (3 * mem.E + 3 * mem.N)
    gates = reports + 17
    trace = schedules * (
        Fraction(2 * mem.N, 1 << 384) + Fraction(6 * gates, 1 << (b // 2))
    )
    tails = schedules * Fraction(2 * reports, 1 << t)
    switches = Fraction(2 * cap, 1 << mem.FINE)
    return dict(
        schedules=schedules,
        drive_norm_upper=pulse,
        cap=cap,
        qubits=mem.QUBITS,
        exponent=b,
        tail_exponent=t,
        reports=reports,
        gates=gates,
        trace=upper(trace),
        tails=upper(tails),
        switches=upper(switches),
        total=upper(trace / 2 + tails + switches),
    )


def check(name):
    log, tape, hands, receipts, lab = receive.load(name)
    released = lab[:, 0, 0] == 1
    readings = exchange.replay(log, tape, lab)
    original, tail = exchange.pilot()
    output = []
    for j, (u, v) in enumerate(exchange.PORTS):
        hits = []
        sent = []
        distance = []
        rates = tape["rate"][released]
        for n, row in enumerate(rates, 1):
            x = mem.center(row[u, 1]) - mem.center(row[v, 1])
            for events, wave in [(sent, original[j]), (hits, tail[j])]:
                for k, sign in events:
                    x -= sign * Fraction(float(wave[n - k - 1]))
            gap = abs(x) - int(exchange.THRESHOLD)
            distance.append(abs(gap))
            if gap >= 0:
                hits.append((n, 1 if x > 0 else -1))
            if n < len(rates) and rates[n, u, 3] != 0:
                sent.append((n, exchange.bit(lab[released][n - 1, exchange.HOMES[j]])))
        if sent != readings[j]["sent"] or hits != readings[j]["received"]:
            raise ValueError("changed local transmissions")
        output.append(
            dict(home=exchange.HOMES[j], hits=hits, minimum_margin=float(min(distance)))
        )
    return dict(receipts=receipts, detectors=output)


if __name__ == "__main__":
    result = dict(budget=budget(), records={k: check(k) for k in exchange.CONFIG})
    print(result["budget"])
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
