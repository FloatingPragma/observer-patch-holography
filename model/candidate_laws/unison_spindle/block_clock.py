"""An unbounded family of clocks on the Spindle exchanges.

All signs are conditional on the recorded settings. No new hand is released.
"""
import json
from math import isqrt

import numpy as np

from ..unison_loom import appointment_chart as chart, seal_clock
from . import charged_flight as cf

# One active period in block units is 108 + 1/(24 L).
BASE = 108


def layout(info, last):
    """Integer part of the clock. Each shared slot has at least six blocks."""
    mesh = cf.clock.reader.layout(info)
    peer, diff = chart.table(mesh)
    k = chart.fit(peer, 36*(1+diff)-6)
    if k is None:
        raise ValueError("insufficient overlap")
    starts = k[mesh.pair]+36*mesh.slot
    departure = starts.max(axis=1)+2
    if np.min(starts.min(axis=1)+36-departure) < 4:
        raise ValueError("insufficient time for the journey")
    # Distances in blocks. Each clock feeds the same slot arrangement,
    # even with 0.001 expansion per active period.
    radius = 7 if info["level"] == 2 else 4
    xyz = radius*chart.moment_map.bearings(info)
    left, right = mesh.pair.T
    dist = np.linalg.norm(xyz[left]-xyz[right], axis=1)
    growth = np.exp(.001*(last+k.max()/BASE))
    slack = BASE-abs(k[left]-k[right])-growth*dist
    if dist.min() <= 1 or growth*dist.max() >= np.sqrt(11)/2 or min(slack) <= 0:
        raise ValueError("infeasible contacts")
    return k, departure, dict(window=int(min(starts.min(axis=1)+36-starts.max(axis=1))),
                              near=float(dist.min()), far=float(dist.max()*growth),
                              packet=float(min(slack)), max_offset=int(k.max()))


def exposures(info, signs):
    """All active and terminal signs, including those outside the fitting window."""
    rows, last = cf.traces(info, signs)
    delay = seal_clock.distances(info["neighbors"]).max(axis=1)+1
    end = info["passes"]+delay
    k, departure, bounds = layout(info, int(max(end)))
    # Each block holds two batches of L revolutions. The two charts lose
    # either one or both batches per flight. Both have the same frequency.
    available = BASE*rows["age"]+k[rows["end"]]-k[rows["origin"]]
    active = 2*available[:, None]-rows["hops"][:, None]*np.array([1, 2])
    sealed = 2*BASE*(end-last)
    if active.min() < 0 or int(sum(rows["age"])+sum(end-last)) != sum(end):
        raise ValueError("incomplete clock histories")
    return rows, active, sealed, k, departure, bounds


def winding(m):
    """L = F_m and P = F_(m+2) give |rho L - P| < 1/L."""
    if m < 2:
        raise ValueError("need a positive Fibonacci denominator")
    a, b = 0, 1
    for _ in range(m):
        a, b = b, a+b
    if (a+b)**2-3*a*(a+b)+a*a != (-1)**m:
        raise ArithmeticError("wrong quadratic norm")
    return a, a+b


def variation(square, length):
    """Upper bound in units of 1e-9, rounded up with integers."""
    if square < 0 or length <= 0:
        raise ValueError("invalid input")
    # pi < 22/7 and |rho L - P| < 1/L.
    return 1+isqrt((22*10**9)**2*int(square))//(7*int(length))


def history(key, length):
    info, _, signs = cf.delivery(key)
    rows, active, sealed, _, _, bounds = exposures(info, signs)
    if len(rows) != cf.bookings()[key]["signs"]:
        raise ValueError("missing detector")
    square = int(active[:, 0]@active[:, 0]+sealed@sealed)
    gap = int(rows["hops"]@rows["hops"])
    used = cf.select(rows)
    out = dict(bounds, active=len(rows), seals=len(sealed), charged_pairs=len(used),
               square=square, gap=gap, tv_billionths=variation(square, length))
    if key == "L2-9093":
        # A recorded four-flight return. Verify that every next origin resets
        # on the preceding delivery, without assuming the Loom signs.
        path = []
        for t, i, j in [(5, 271, 268), (6, 268, 269), (7, 269, 271)]:
            hit = (rows["write"] == t) & (rows["origin"] == i)
            row, = rows[hit]
            if (row["age"] != 1 or row["end"] != j or
                    row["opening"] != -1 or row["closing"] != -1):
                raise ValueError("different charge")
            path.append([int(row["hops"]), active[hit][0].tolist(), bool(row["plus"])])
        if sum(x[0] for x in path) != 4 or [sum(x[1][j] for x in path) for j in (0, 1)] != [644, 640]:
            raise ValueError("different return")
        out["return271"] = path
    return out


def race():
    """Additional comparison, never a sign from the archive.

    Launch from 271 just after write four in each trial chart. The
    counting event is back at 271. Spindle has no immediate mirrors.
    """
    from scipy.optimize import brentq

    info, _, signs = cf.delivery("L2-9093")
    _, _, _, k, _, _ = exposures(info, signs)
    length, _ = winding(50)
    block = 1/(BASE+1/(24*length))
    xyz = 7*chart.moment_map.bearings(info)
    dist = np.linalg.norm(xyz[271]-xyz[268])
    start = 4/block+k[271]
    out = []
    for h in (0., .001):
        growth = h*block

        def run(loss):
            elapsed = 0.
            for _ in range(8 if loss else 10):
                t = start+elapsed
                light = -np.log1p(-growth*dist*np.exp(growth*t))/growth if growth else dist
                if loss:
                    def mismatch(span):
                        return span-chart.proper(growth, t, dist, span)-loss
                    elapsed += brentq(mismatch, light+1.e-10, 3.)
                else:
                    elapsed += light
            return float(elapsed)
        out.append(dict(h=h, initial=float(dist*np.exp(growth*start)), light=run(0.),
                        full=run(1.), half=run(.5)))
    return out


def collect(m=50):
    length, numerator = winding(m)
    records = {key:history(key, length) for key in cf.bookings()}
    square = sum(row["square"] for row in records.values())
    gap = sum(row["gap"] for row in records.values())
    return dict(batch=length, numerator=numerator, extra=2*BASE*length, records=records,
                square=square, tv_billionths=variation(square, length), gap=gap,
                between_billionths=variation(gap, length))


if __name__ == "__main__":
    print(json.dumps(dict(comparison=collect(), proposal=race()), indent=2, allow_nan=False))
