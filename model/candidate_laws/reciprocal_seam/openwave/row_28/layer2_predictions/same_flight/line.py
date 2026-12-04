"""Compare independently resolved local spectral lines on a marked rank-49 field flight."""

import argparse
from copy import deepcopy
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
import json
from math import acos, ceil, comb, floor
from pathlib import Path
from urllib.request import Request, urlopen

from sympy import Matrix

from ....row_29.finite_pulse import STEP
from ....row_29.layer2_receiver.native_line import MANIFEST, choose_layout, require
from ....row_29.spatial_carrier import prepare_wave, source
from ....verify_receiving_shards import ARCHIVE


RUNS = Path(__file__).resolve().parents[4] / "runs"
GRID = 2**40
MARKS = {5: 1, 29: -1}
TICKS = 124
TIMING_ROWS = {1557806148: 52747101, 1557806169: 52747122, 1557806856: 52747809}
TIMING_MOUTHS = {1557806148: (0, 2, 8), 1557806169: (0, 2, 8), 1557806856: (10, 3, 1)}


def reacquire_timing_mouths():
    """Compare the public station keys and port bytes with the compact calibration."""
    run = "level202-r7904"
    with urlopen(ARCHIVE+run+"/manifest.json", timeout=30) as response:
        raw = response.read(65536)
    require(sha256(raw).hexdigest() == MANIFEST, "Public manifest differs from the field release")
    manifest = json.loads(raw)
    for owner, row in TIMING_ROWS.items():
        for name, expected in (("keys.u64", owner.to_bytes(8, "little")), ("ports.u8", bytes(TIMING_MOUTHS[owner]))):
            member = f"{run}/material/{name}"
            width = len(expected)
            lo, hi = row*width, (row+1)*width-1
            total = manifest["files"][member]["bytes"]
            require(total == width*manifest["owners"], "Station table width disagrees with the manifest")
            request = Request(ARCHIVE+member, headers={"Range": f"bytes={lo}-{hi}"})
            with urlopen(request, timeout=30) as response:
                require(response.status == 206 and response.headers["Content-Range"] == f"bytes {lo}-{hi}/{total}"
                        and response.read(width+1) == expected, "Public station range differs from the deposit")


@cache
def layout():
    chart, keys, central, taps, digest = choose_layout(RUNS)
    return chart, keys, central, taps, digest, source(chart)


def _acquire(weights, updates, reverse, central_launch=False, shared_receiver=False):
    chart, keys, central, taps, _, (parked, stocks, routes, _) = layout()
    require(type(updates) is int and updates > 0 and
            all(type(t) is int and 1 <= t <= updates and type(w) is int
                for t, w in weights.items()), "Invalid field booking or exposure range")
    near, far = reversed(taps) if reverse else taps
    if shared_receiver:
        require(reverse, "The held shared-rim receiver is booked for a right launch")
        far = tuple(reversed(central[0]))
    loop = keys[1] if central_launch else keys[2 if reverse else 0]
    write_seam = central[2] if central_launch else near
    blank, field = deepcopy(parked), deepcopy(parked)
    data = {"source_rim": list(near), "receiver_rim": list(far), "source_write": [],
            "source_increment": [], "receiver_increment": [], "source_meter": [], "receiver_meter": []}
    for t in range(1, updates+1):
        before_write = field.read(*write_seam)
        weight = weights.get(t, 0)
        if weight:
            field = prepare_wave(chart, field, stocks, routes, {loop: weight})
        observed_write = (field.read(*write_seam)-before_write) / Q(3)
        require(observed_write == weight, "Local source rim disagrees with the returning charge booking")
        data["source_write"].append(observed_write)
        before = [(field.read(*e), blank.read(*e)) for e in (near, far)]
        field.step(STEP)
        blank.step(STEP)
        for label, e, (start, parked_start) in zip(("source", "receiver"), (near, far), before, strict=True):
            end, parked_end = field.read(*e), blank.read(*e)
            data[label+"_increment"].append(end-start-parked_end+parked_start)
            count = round(GRID*end)-round(GRID*start)-round(GRID*parked_end)+round(GRID*parked_start)
            data[label+"_meter"].append(count)
    require(field.divergence() == parked.divergence() == blank.divergence(),
            "Free evolution or charge booking changed the final material divergence")
    return data


def packet(weights, updates, reverse=False, shared_receiver=False):
    """Signed, parked-subtracted readings indexed from kick 1, plus the launching rim's writes."""
    return _acquire(weights, updates, reverse, shared_receiver=shared_receiver)


def shifted(samples, center, order):
    """Apply (advance + regress)^order on the observer's retained sample grid."""
    return sum(comb(order, k)*samples[center+2*k-order] for k in range(order+1))


def root_brackets(coefficients, uncertainty):
    """Isolate all simple translated-line roots by exact, interval-certified sign changes."""
    def sign(x):
        value = x**len(coefficients) + sum(c*x**i for i, c in enumerate(coefficients))
        radius = uncertainty*sum(abs(x)**i for i in range(len(coefficients)))
        return int(value > radius) - int(value < -radius)

    grid = [Q(n, 64) for n in range(-128, 129)]
    visible = [(x, s) for x in grid if (s := sign(x))]
    brackets = []
    for (lo, slo), (hi, shi) in zip(visible, visible[1:]):
        if slo == shi:
            continue
        # If a sign is unresolved, keep both safe endpoints and refine on
        # either side. Midpoint bisection alone stalls on a rational root.
        for _ in range(32):
            points = [lo+(hi-lo)*i/4 for i in (1, 2, 3)]
            tagged = [(x, sign(x)) for x in points]
            new_lo = max([lo, *(x for x, s in tagged if s == slo)])
            new_hi = min([hi, *(x for x, s in tagged if s == shi)])
            if (lo, hi) == (new_lo, new_hi):
                break
            lo, hi = new_lo, new_hi
        brackets.append((lo, hi))
    require(len(brackets) == len(coefficients), "Spectral branches unresolved at this precision")
    return brackets


def spectrum(counts, cadence, degree=3):
    """Infer a monic polynomial from local digitized flux only, then challenge it on later readings."""
    # Counts are sums and differences of four nearest-grid readings. A common
    # field law gives a recurrence of degree at most the three open faces.
    require(cadence in (1, 2) and degree in (2, 3), "Unregistered receiver setting")
    readings = [x for t, x in enumerate(counts, 1) if t >= 32 and t % cadence == 0]
    nfit = 28
    require(len(readings) >= nfit + 2*degree+1, "Missing a disjoint held window")
    fit = range(degree, nfit-degree)
    matrix = Matrix([[shifted(readings, n, j) for j in range(degree)] for n in fit])
    target = Matrix([-shifted(readings, n, degree) for n in fit])
    gram = matrix.T*matrix
    require(bool(gram.det()), "The local record has unobservable or absent branches")
    left = gram.inv()*matrix.T
    coeff = [Q(v) for v in left*target]
    inverse_norm = max(sum(abs(Q(x)) for x in row) for row in left.tolist())
    # In integer counts the error of each contrast is <= 2. Multiplying
    # each timing-shift column amplifies it by at most its positive tap sum.
    fit_noise = 2*sum(2**j for j in range(degree))
    reserve = 1-inverse_norm*fit_noise
    require(reserve > 0, "The calibrated counts do not resolve this many spectral branches")
    rhs_noise = 2*(2**degree + sum(2**j*abs(c) for j, c in enumerate(coeff)))
    uncertainty = inverse_norm*rhs_noise/reserve
    roots = root_brackets(coeff, uncertainty)
    # The latest reading in (advance + regress)^degree has coefficient one.
    # Forecast each unread count from the preceding 2*degree measurements,
    # starting at the training boundary. The coefficient fit stays frozen.
    max_bound = 0
    for t in range(nfit, len(readings)):
        n = t - degree
        row = [shifted(readings, n, j) for j in range(degree)]
        history = sum(comb(degree, k)*readings[t-2*degree+2*k] for k in range(degree))
        forecast = -history - sum(v*c for v, c in zip(row, coeff, strict=True))
        bound = rhs_noise + uncertainty*sum(abs(v)+2*2**j for j, v in enumerate(row))
        max_bound = max(max_bound, bound)
        require(abs(readings[t]-forecast) <= bound, "A reserved temporal reading rejects the recovered lines")
    # These are principal cosine phases of the retained samples. Interpreting
    # them as unwrapped angles needs the chart's band bound or a denser read.
    phases = [(acos(float(hi/2)), acos(float(lo/2))) for lo, hi in reversed(roots)]
    return {"read_every": cadence, "fit_readings": nfit, "held_forecasts": len(readings)-nfit,
            "held_windows": len(readings)-nfit-2*degree, "maximum_forecast_half_width_counts": ceil(max_bound),
            "meter_counts": readings, "maximum_coefficient_error": ceil(uncertainty*10**12)/10**12,
            "twice_cosine_in_trillionths":
                [[floor(lo*10**12), ceil(hi*10**12)] for lo, hi in reversed(roots)],
            "phase_nanoradians_per_retained_interval":
                [[floor(lo*1e9)-1, ceil(hi*1e9)+1] for lo, hi in phases]}


def run():
    _, _, _, _, digest, _ = layout()
    panels = {}
    for name, reverse, shared in (("forward", False, False), ("reverse", True, False),
                                  ("right_to_shared", True, True)):
        flight = packet(MARKS, TICKS, reverse, shared_receiver=shared)
        near = spectrum(flight["source_meter"], 1)
        far = spectrum(flight["receiver_meter"], 1)
        skipped = spectrum(flight["receiver_meter"], 2)
        panels[name] = {"source_rim": flight["source_rim"], "receiver_rim": flight["receiver_rim"],
                        "source": near, "receiver": far, "receiver_every_other": skipped}
    central = _acquire(MARKS, TICKS, False, central_launch=True)
    control = spectrum(central["receiver_meter"], 1, degree=2)
    return {"manifest_sha256": MANIFEST, "wiring_sha256": digest, "counts_per_flux_unit": GRID,
            "clock_station_archive_rows_and_physical_mouths": [
                [owner, TIMING_ROWS[owner], list(TIMING_MOUTHS[owner])] for owner in sorted(TIMING_ROWS)],
            "marks_by_kick": [[t, v] for t,v in MARKS.items()], "directions": panels,
            "central_launch_two_visible_lines": control}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reacquire", action="store_true", help="compare the three stations with the public archive")
    args = parser.parse_args()
    if args.reacquire:
        reacquire_timing_mouths()
        print("Verified the native keys and all three physical mouths at each of the three clock stations.")
    else:
        print(json.dumps(run(), indent=2, allow_nan=False))
