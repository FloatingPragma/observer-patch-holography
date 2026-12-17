"""Link masked opening predictions to a separate, one-ended spectrum measurement."""

from collections import Counter
import json
from math import acos, log, pi, sin, sqrt
import sys

import numpy as np

from ....openwave.row_04 import pair_sites, pair_window
from ..receivers import stream
from . import detectors, journals, pulse

N = 2**48
RADIUS = sqrt(log(2*352*5/.001)/(2*N))+1e-10


def forecast(hits):
    """No registration, stock sign, tag information or second-end data."""
    p, y = np.array(hits)/N
    a, w = pair_window.infer(p, y)
    lo = (y-RADIUS)/(2*(p+RADIUS))-1
    hi = (y+RADIUS)/(2*(p-RADIUS))-1
    if not -.01 < lo <= hi < .01:
        raise ValueError("Outside calibrated branch")
    plain = pair_window.forecast(p, y, RADIUS)
    # A mark on the first visit leaves two exclusive paths for the remaining 256.
    q = pair_window.hit(a, w, 256)
    copied = p*(1-q)+(1-p)*q
    if not 0 <= q <= 1:
        raise ArithmeticError("Unphysical continuation")
    # p+q-2pq is 1-Lipschitz in each argument. The 257 envelope also covers 256.
    return (acos(hi), acos(lo)), [*plain, (copied, plain[1][1]+RADIUS)]


def families(intervals):
    """Set the number of groups by overlap alone. Require a common intersection."""
    groups = []
    end = -1
    for i, (low, high) in sorted(enumerate(intervals), key=lambda x: tuple(x[1])):
        if low > end:
            groups.append([])
        groups[-1].append(i)
        end = max(end, high)
    return groups


def contact(hits):
    """Second-end transfer and opposite quarter turns. Enclose g and 2d."""
    p, plus, minus = np.array(hits)/N
    eps = sqrt(log(2*352*3/.001)/(2*N))+1e-10
    if not eps < min(p, plus, minus) <= max(p, plus, minus) < 1-eps:
        raise ValueError("Invalid contact counts")
    bounds = []
    for e in (-eps, eps):
        bounds.append(np.sqrt((np.array([plus, minus])+e)/(2*(p-e))))
    (ul, vl), (uh, vh) = bounds
    if not (0 < vl < vh < ul < uh and (uh+vh)/2 < 1):
        raise ValueError("Outside the positive, short contact branch")
    low, high = acos((uh+vh)/2), acos((ul+vl)/2)
    a, b = low/sin(low), high/sin(high)
    # r/sin r increases on this branch. Enlarge for floating-point evaluation.
    return (sqrt(p-eps)*a-1e-10, sqrt(p+eps)*b+1e-10), ((ul-vh)*a-1e-10, (uh-vl)*b+1e-10)


def independent_transfer(hits, classes):
    """Transfer every second-end calibration to the three ordinary centre stops."""
    intervals = np.array([contact(row) for row in hits])
    groups = families(intervals[:, 1])
    if len(groups) != 3 or list(map(set, groups)) != list(map(set, classes)):
        raise ArithmeticError("Independent spectral families disagree")
    gaps = []
    results = []
    for q, group in zip(pulse.CONTRASTS, groups, strict=True):
        measured = intervals[group]
        lo = measured[:, :, 0].min(axis=0)
        hi = measured[:, :, 1].max(axis=0)
        if np.any(measured[:, :, 0].max(axis=0) > measured[:, :, 1].min(axis=0)):
            raise ArithmeticError("Incompatible calibrations within a family")
        # A common phase drops out. Per layer the remaining difference in
        # operator norm is at most |dg| + |d(2d)|/2. Keep the entire union.
        ref = np.array([pi/4, q*q/108])
        deviation = np.maximum(abs(lo-ref), abs(hi-ref))
        layer = deviation[0]+deviation[1]/2
        # Trace distance <= sum of per-layer deviations, also with a reference.
        x, y = 3*(4+2*11+3*29)*layer, 3*29*layer
        if x >= .005 or y >= .10:
            raise ArithmeticError("Calibration too broad to use the separating thresholds")
        gaps.append((lo[1], hi[1]))
        results.append(dict(g=[lo[0], hi[0]], detuning=[lo[1], hi[1]], x_error=x, y_error=y))
    for result, (lo, hi) in zip(results, gaps, strict=True):
        result["ratio_to_first"] = [lo/gaps[0][1], hi/gaps[0][0]]
    return results


def two_ends(root):
    _, bank = detectors.index(root, "mass-pairs")
    if bank["confirmation"]["earlyN"] != N or bank["confirmation"]["stops"] != [103, 257]:
        raise ValueError("Wrong detector window")
    rows = bank["records"]
    intervals, predictions = zip(*(forecast(row["early"][:2]) for row in rows))
    classes = families(intervals)
    calibration = independent_transfer([row["early"][2:] for row in rows], classes)

    # Score the other home only after constructing the intervals and their grouping.
    sites = pair_sites.cases()
    if len(sites) != 352:
        raise ValueError("Wrong paired panel")
    for row, site in zip(rows, sites, strict=True):
        if any(row[k] != site[k] for k in ("homes", "charges", "times", "coords")):
            raise ValueError("Different appointment")
    tests = np.array(predictions)
    observed = np.array([r["late"][1] for r in rows])/N
    miss = abs(tests[:, :, 0]-observed)
    ratio = miss/tests[:, :, 1]
    if np.max(ratio) > 1:
        raise ArithmeticError("Second home disagrees")
    info = []
    for group in classes:
        low = max(intervals[j][0] for j in group)
        high = min(intervals[j][1] for j in group)
        if low > high:
            raise ArithmeticError("Intervals overlap only through chaining")
        signatures = Counter("/".join(map(str, sites[j]["charges"])) for j in group)
        info.append(dict(n=len(group), interval=[low, high], charges=dict(signatures)))
    rotated = abs(np.roll(observed, 1, axis=0)-tests[:, :, 0])
    return dict(envelopes=info, calibration=calibration, tests=int(ratio.size), maximum=float(miss.max()),
                max_ratio=float(ratio.max()),
                rotated_matches=int(np.all(rotated <= tests[:, :, 1], axis=1).sum()),
                copied_mismatches=int((abs(observed[:, 2]-tests[:, 1, 0]) > tests[:, 1, 1]).sum()))


def sky(root):
    """Test the opening rule away from the closed-component selection."""
    _, data = detectors.index(root, "sky")
    if tuple(data["panel"]) != stream.PANEL:
        raise ValueError("Different registration")
    records = np.array([np.array([t, slots]).T for name, _, t, slots, _ in data["rows"]
                        if name not in stream.PANEL])
    result = []
    for i in range(7):
        six = np.delete(records, i, axis=1)
        definite = unique = exact = 0
        for visible, answer in zip(six, records[:, i], strict=True):
            strict, menu = journals.options(visible, i)
            if tuple(answer) not in menu:
                raise ArithmeticError("Missed sky entry")
            definite += int(strict)
            unique += int(len({v for v, _ in menu}) == 1)
            exact += int(len(menu) == 1)
        result.append([len(records), definite, unique, exact])
    return result


if __name__ == "__main__":
    print(json.dumps(dict(spectra=two_ends(sys.argv[1]), sky=sky(sys.argv[1])), indent=2))
