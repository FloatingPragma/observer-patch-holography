"""An equal-charge timing comparison and one face test on the 66-owner guide."""

from collections import Counter
from fractions import Fraction
import json
from math import comb, pi, sin, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal

from ....electric import CHARGE_THIRDS, swap_term
from ...row_29.forced_step.forced_step import sphere_chart
from . import alternating_source as source, band_clock, band_current, band_edge


def transfer(path, branches, word):
    """Transpositions by dressed swaps. Put exactly one colour 2 at the entrance."""
    supply = [(j, branch[:k+1]) for j, branch in enumerate(branches)
              for k, site in enumerate(branch) if word[site] in (1, 2, 3)]
    donors = []
    quota = {1: 33, 2: 1, 3: 32}
    for j, route in supply:
        label = word[route[-1]]
        if quota[label]:
            quota[label] -= 1
            if label == 2:
                donors.insert(0, (j, route))
            else:
                donors.append((j, route))
    if any(quota.values()):
        raise ValueError("Missing colour supply")
    for start, (end, branch) in enumerate(donors):
        trunk = path[start:end+1] if end >= start else path[end:start+1][::-1]
        route = trunk+branch
        edges = list(zip(route, route[1:]))
        yield from edges
        yield from edges[-2::-1]


def loading():
    """Both sharp entrance choices route to lower at index zero before loading."""
    path, arms = source.source()
    source.verify(path, arms)
    edges = source.links(path, arms)
    initial = source.preparation(path, arms)
    initial[path[0]], initial[path[1]] = source.L, source.U
    word = initial.copy()
    field = source.field(edges, initial)
    swaps = list(transfer(path, arms, initial))

    def apply(steps):
        for i, j in steps:
            a, b = (i, j) if (i, j) in field else (j, i)
            column = swap_term(word[a], word[b], field[a, b])
            word[a], word[b], field[a, b] = column.left, column.right, column.flux
            if field != source.field(edges, word):
                raise ValueError("An exchange left a different field history")

    apply(swaps)
    count = Counter(word[j] for j in path)
    if word[path[0]] != 2 or count != {1: 33, 2: 1, 3: 32}:
        raise ValueError("Expected one tagged colour on the mobile path")
    if any(CHARGE_THIRDS[word[j]] != 1 for j in path):
        raise ValueError("An exchange could change the electric reference")
    data = dict(swaps=len(swaps), mobile_labels=[word[j] for j in path],
                squares=sum(x*x for x in field.values()), spectator_words=comb(65, 33))
    apply(reversed(swaps))
    if word != initial:
        raise ValueError("The inverse transfer failed")
    return data


def widths(lines):
    """Half the time-frequency difference on each symmetric pair of moving lines."""
    m = len(lines)//2
    return (lines[m+1:]-lines[m-1:0:-1])/2


def compare(charged, neutral, error):
    """Only the first paired widths fix the trial mass. The other pairs can fail."""
    x, y = widths(charged), widths(neutral)
    if min(x.min(), y.min()) <= error:
        raise ValueError("The moving pairs are unresolved")
    lower = (x-error)**2-(y+error)**2
    upper = (x+error)**2-(y-error)**2
    if lower[0] <= 0:
        raise ValueError("No resolved positive first comparison")
    missed = (upper < lower[0]) | (lower > upper[0])
    joint = None if lower.max() > upper.min() else [sqrt(lower.max()), sqrt(upper.min())]
    return dict(first=[sqrt(lower[0]), sqrt(upper[0])], joint=joint,
                missed=(np.flatnonzero(missed)+1).tolist(),
                negative=(np.flatnonzero(upper < 0)+1).tolist(),
                charged=x.tolist(), neutral=y.tolist())


def flight(launch, delta, gain, time):
    """Mean displacement from direct open-chain release, in pitches per unit time."""
    diag = float(delta)*band_current.PARITY + gain
    diag[[0, -1]] -= gain/2
    w, v = eigh_tridiagonal(diag, np.full(len(diag)-1, -gain/2))
    out = v @ (np.exp(-1j*w*time)*(v.T @ launch))
    return float((abs(out)**2-abs(launch)**2) @ band_current.INDEX / time)


def packet_test(neutral, error, first):
    """Use one neutral interval and the first comparison. No input to the launch."""
    j = widths(neutral)[0]/sin(pi/len(neutral))
    dj = error/sin(pi/len(neutral))
    delta, dd = sum(first)/2, (first[1]-first[0])/2
    time = 4
    rows = []
    for r in (1, 11, 22):
        q = pi*r/len(neutral)
        # Both sublattices have equal weight and phase after stripping the carrier.
        wave = band_current.packet(q, 1, 1, 0)
        rows.append(dict(r=r, neutral_mean=flight(wave, 0, 1, time),
                         forecast=flight(wave, delta, j, time),
                         error=float(dj+j*time*(dj+dd)),
                         full=band_current.drift(wave, 1, 12),
                         half=band_current.drift(wave, .5, 12)))
    return rows


def carriers():
    """Carrier comparison using the signed-pulse calibration for preparation."""
    delta = band_current.fit(band_current.drift(band_current.doublet(), 1, 6))
    result = []
    for r in (1, 11, 22):
        q = pi*r/66
        ref = band_current.current(band_current.packet(q, 1, 1, 0), 1, 0)
        tag = band_current.current(band_current.packet(q, 1, 1, delta), 1, delta)
        ratio = tag["raw_velocity"]/ref["raw_velocity"]
        result.append(dict(r=r, neutral_speed=ref["velocity"], charge_speed=tag["velocity"],
                           relative_edge=tag["centered"]*sqrt(1-ratio**2),
                           fixed_speed_edge=tag["centered"]*sqrt(1-tag["velocity"]**2)))
    return result


def optical_chart(setting):
    """The actual tree, the tree with one hexagon restored, or the full enrollment."""
    w = source.archive()
    peers, back = w["peers"], w["back"]
    path, arms = source.source()
    if setting == "full":
        mask = w["enrolled"]
    elif setting in ("tree", "hexagon"):
        mask = np.zeros_like(w["enrolled"])
        for i, j in source.links(path, arms)+(((1318, 1319),) if setting == "hexagon" else ()):
            if j not in peers[i, w["enrolled"][i]]:
                raise ValueError("A field edge is absent from the enrollment")
            mask[i, peers[i] == j] = mask[j, peers[j] == i] = True
    else:
        raise ValueError("Unknown aperture")
    return sphere_chart(setting, "level4", peers, back, mask, observer=path[33])


def optical_test():
    """Read the response to a sharp charge transfer at the neighboring seam."""
    path, arms = source.source()
    a, b, c = path[32:35]
    response = {}
    for setting in ("tree", "full", "hexagon"):
        chart = optical_chart(setting)
        # Write +3 from a towards b. Read from b towards c after the free step.
        kick = chart.index[min(a, b), max(a, b)]
        receiver = chart.index[min(b, c), max(b, c)]
        coupling = sum((rim.get(kick, 0)*rim.get(receiver, 0)/area
                        for rim, area in zip(chart.curl, chart.areas, strict=True)), Fraction())
        change = -coupling/3 * (1 if (a < b) == (b < c) else -1)
        response[setting] = str(change)
        if setting == "hexagon":
            loop = chart
    # The hexagon adds exactly one circulation. Relax each site's sharp field.
    if sorted(loop.areas) != [1, 2559] or loop.bridges != 191:
        raise ValueError("The reopened hexagon changed")
    rim = loop.curl[loop.areas.index(1)]
    word = source.preparation(path, arms)
    word.update(dict.fromkeys(path, source.U))
    relaxed = []
    for site in (a, b, c):
        f = source.field(source.links(path, arms), {**word, site: source.L})
        cost = sum(x*x for x in f.values())
        signed = {**f, **{(j, i): -v for (i, j), v in f.items()}}
        circulation = sum(v*signed.get(loop.seams[i], 0) for i, v in rim.items())
        relaxed.append((cost-Fraction(circulation**2, 6))/36)
    return dict(kick_response=response, hexagon_costs=list(map(str, relaxed)),
                hexagon_work=[str(y-x) for x, y in zip(relaxed, relaxed[1:])])


def run():
    data = loading()
    rng = np.random.default_rng(50175019)
    neutral, error = band_edge.acquire([data["squares"]]*66, 1, rng)
    costs = source.verify(*source.source())[2]
    full, _ = band_edge.acquire(costs, 1, rng)
    half, _ = band_edge.acquire(costs, .5, rng)
    fit = compare(full, neutral, error)
    jlo, jhi = [(widths(neutral)[0]+s*error)/sin(pi/len(neutral)) for s in (-1, 1)]
    inertia = [fit["first"][0]/jhi**2, fit["first"][1]/jlo**2]
    return dict(preparation=data, readings=[x.tolist() for x in (neutral, full, half)],
                error=error, confidence_loss=band_clock.tail_bound(),
                neutral_rate=[jlo, jhi], inertia=inertia,
                full=fit, half=compare(half, neutral, error),
                packets=packet_test(neutral, error, fit["first"]), carriers=carriers(),
                optical=optical_test())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
