"""Check a conditional transfer from the charged v4 pulse at 1950."""

import json
from math import pi

import numpy as np

from ......openwave.row_23 import source_meter as meter
from ...read import Unresolved, intersects
from . import SIZE, T, reader as r


def least_link():
    """Enclose the smallest singular value of I−2S by exact leading minors."""
    iv = meter.iv
    den = 10**15
    lo, hi = 0, den
    while lo+1 < hi:
        trial = (lo+hi)//2
        a, b = 1, den**2-trial**2
        for _ in range(7):
            a, b = b, (5*den**2-trial**2)*b-4*den**4*a
            if b <= 0:
                break
        if b > 0:
            lo = trial
        else:
            hi = trial
    return iv.mpf([lo, hi])/den


def calibration(rows):
    """Select the exchange lift using only the two measured fields and pulses."""
    iv = meter.iv
    if [(row["field"], row["kick"]) for row in rows] != [(-1, 27), (0, 27)]:
        raise ValueError("Wrong holding fields")
    chi = meter.fit(rows)
    intervals = []
    for row in rows:
        folded, gap, x, _, _ = meter.meter(row)
        allowed = chi*gap
        if not 0 < allowed.a <= allowed.b < iv.pi.a:
            raise Unresolved("Exchange lift unresolved")
        if not intersects(meter.bounds(folded), meter.bounds(allowed)):
            raise Unresolved("Clock and pulse disagree")
        intervals.append(folded*iv.sqrt(1-x)/2)
    bands = meter.intersect(intervals[:1], intervals[1:])
    if len(bands) != 1:
        raise Unresolved("No shared exchange")
    g = bands[0]
    m = T*g*least_link()/4
    return dict(chi=meter.bounds(chi), exchange=meter.bounds(g), rest=meter.bounds(m),
                speed=meter.bounds(iv.sin(g)/2), electric_ratio=meter.bounds(m/(9*T*chi)))


def pinned():
    saved = json.loads(meter.OUT.read_bytes())
    if (saved["release"] != "20261203-electric-seams-v1" or saved["holders"][8] != 1950
            or saved["manifest_sha256"] !=
            "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"):
        raise ValueError("Unexpected calibration")
    return calibration(saved["panels"][:2])


def from_work(upper, scale, speed):
    """Use a single normal harmonic with no multiplicity or efficiency input."""
    e = r.magnitude(upper, scale["fee"], r.shift_bound(0, 0, 1))
    kinetic = e**2-scale["rest"][::-1]**2
    if kinetic[0] <= 0:
        raise Unresolved("No higher line")
    sine = np.sqrt(kinetic)/(T*np.array(speed)[::-1])
    if not 0 < sine[0] <= sine[1] < 1:
        raise Unresolved("No principal normal angle")
    return 2*pi/np.arcsin(sine[::-1])


def audit(data, report, control):
    found, _ = r.peaks(data)
    scale = r.fit(found)
    work = from_work(r.vertical(found), scale, control["speed"])
    depth = report["frame"]["period"]
    # Attenuate all transfer hits and count a lost hit as a null. This is
    # an exact population control for the multiplicity formula.
    attenuated = report["frame"]["volume"]*128/(124*SIZE**2)
    direct = report["measured"]-report["fee"][::-1]
    return dict(period_from_work=work, period_from_loss=attenuated,
                volume_pass=bool(work[0] <= depth <= work[1]),
                rest_pass=bool(intersects(report["rest"], report["parity"], control["rest"], direct)),
                lateral_pass=bool(intersects(report["frame"]["lateral"], control["speed"])),
                normal_pass=bool(intersects(report["frame"]["normal"], control["speed"])),
                lifted_pass=bool(intersects(direct, np.array(control["rest"])+2*pi*T)))


if __name__ == "__main__":
    from .__main__ import encode, run

    unit = pinned()
    results = {"calibration": unit}
    for case, rows in run(raw=True).items():
        results[case] = {k: audit(v["data"], v["report"], unit) for k, v in rows.items()}
    print(json.dumps(results, default=encode, indent=2, allow_nan=False))
