"""Release two separately prepared charged tags after parking the source contact."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import factorial
from pathlib import Path
import json

import numpy as np

from tools.strict_json import load as read_json
from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...receipts import matches
from ..rim_capacity.acquire import KAPPA, load


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "after-contact.json"
SIZE = 6
UPPER, HOLE = 4, 0
TAGS = (5, 6)
STEP = Q(1, 65536)
SCALE = 10**12
ORDER = 40


def require(ok, message):
    if not ok:
        raise ValueError(message)


def wiring():
    survey = read_json(HERE.parent / "instrumented_survey/wide-readings.json")
    force = read_json(HERE.parent / "source_force/readings.json")
    archive = survey["archive"]
    ring = force["exterior_ring"]
    contact = force["contact"]
    edges = {tuple(sorted(e)) for e in archive["edges"]}
    require(len(ring) == SIZE and len(set(ring)) == SIZE and ring[0] in contact
            and all(tuple(sorted((a, b))) in edges for a, b in zip(ring, ring[1:] + ring[:1]))
            and tuple(sorted(contact)) in edges, "Source or ring wiring differs")
    reserves = {}
    for i in (4, 5):
        spares = {b for edge in edges if ring[i] in edge for b in edge
                  if b not in ring and b not in archive["owners"]}
        require(len(spares) == 1, "The launcher needs a named outside reserve")
        reserves[str(ring[i])] = spares.pop()
    require(all(force["manifests"][f"level202-r{r}"] == digest
                for r, digest in survey["manifests"].items()), "Archive cuts differ")
    guard = next(a for a in contact if a != ring[0])
    for stock in (UPPER, HOLE):
        branches = [dict(zip(archive["owners"], (0, 6, 0, stock, 6, 4), strict=True))]
        for a,b in archive["primary_pairs"]:
            branches = [s | {a:term.left, b:term.right} for s in branches
                        for term in repair_terms(s[a], s[b])]
        require(len(branches) == 16 and all(s[guard] == stock for s in branches),
                "The source-owned guard is not sharp after the two births")
    return dict(release=survey["release"], manifests=survey["manifests"], ring=ring,
                contact=contact, launch_reserves=reserves)


def contact_preparations():
    # On a single link, load contrast commutes with the material permutation.
    # After removing the common cost, U=P_even+exp(-iT)*P_odd.
    books = {}
    for guard in (UPPER, HOLE):
        for time, (re, im) in {"0": (1,0), "pi/2": (0,-1), "pi": (-1,0), "2pi": (1,0)}.items():
            exchanged = swap_term(guard, UPPER, 0)
            require(exchanged.flux == 0 and exchanged.amplitude == 1, "Guard wrote an electric mark")
            amplitudes = defaultdict(lambda: [0,0])
            for key, x, y in [((guard, UPPER), 1+re, im),
                              ((exchanged.left, exchanged.right), 1-re, -im)]:
                amplitudes[key][0] += x
                amplitudes[key][1] += y
            weights = {k: Q(x*x + y*y, 4) for k,(x,y) in amplitudes.items()}
            require(sum(weights.values()) == 1 and len({g for g,m in weights}) == len(weights),
                    "Tracing the guard does not give the asserted ring mixture")
            books[f"{guard}:{time}"] = str(sum((v for (g,m),v in weights.items() if m == HOLE), Q(0)))
    return books


def steps(lift, hole):
    """Possible off-diagonal exchanges, retaining every signed ring winding."""
    at = lift % SIZE
    for j in range(SIZE):
        k = (j + 1) % SIZE
        if j == at or k == at:
            dest = k if j == at else j
            yield j, (lift + (1 if j == at else -1), at if hole == dest else hole)
        elif j == hole or k == hole:
            yield j, (lift, k if j == hole else j)


def pointer(lift, edge, tag):
    # Oriented from edge to edge+1. The reference tag is at lifted site 0;
    # any fixed launch reference is an additive constant in the same sector.
    return -CHARGE_THIRDS[tag] * ((lift + SIZE - 1 - edge) // SIZE)


@cache
def column(lift, hole, tag, gain, native):
    """Integer column of 2*denominator*(H - uniform separated-stock cost)."""
    at = lift % SIZE
    denom = gain.denominator
    moves = list(steps(lift, hole))
    if native:
        stocks = [UPPER] * SIZE
        stocks[at] = tag
        if hole >= 0:
            stocks[hole] = HOLE
        diagonal = Q(0)
        for j, a in enumerate(stocks):
            b = stocks[(j + 1) % SIZE]
            diagonal += gain * (load(a) - load(b))**2 + Q(a != b, 2)
        diagonal -= 2*gain*(load(tag)-1)**2 + 1
        if hole >= 0:
            diagonal -= 2*gain + 1
        for j, (new_lift, _) in moves:
            a, b = stocks[j], stocks[(j + 1) % SIZE]
            term = swap_term(a, b, pointer(lift, j, tag))
            require((term.left, term.right, term.flux, term.amplitude)
                    == (b, a, pointer(new_lift, j, tag), 1), "Incorrect facing pointer")
    else:
        adjacent = hole in ((at + 1) % SIZE, (at - 1) % SIZE)
        diagonal = 2*gain*(load(tag)-1) - Q(1, 2) if adjacent else Q(0)
    coefficient = 2*denom*diagonal
    require(coefficient.denominator == 1, "Unscaled matrix element")
    return [(dest, -denom) for _, dest in moves] + [((lift, hole), int(coefficient))]


def advance(initial, tag, gain, exposure, *, native, order=ORDER):
    """Apply the evolution polynomial to Gaussian-integer amplitudes."""
    denominator = 2 * gain.denominator * exposure.denominator
    common = denominator**order * factorial(order)
    term = initial
    total = defaultdict(lambda: [0, 0])
    factor = common
    for n in range(order + 1):
        nxt = defaultdict(lambda: [0, 0])
        for state, (a, b) in term.items():
            total[state][0] += factor*a
            total[state][1] += factor*b
            if n < order and (a or b):
                for dest, c in column(*state, tag, gain, native):
                    nxt[dest][0] += c*b
                    nxt[dest][1] -= c*a
        if n < order:
            factor = factor * exposure.numerator // (denominator * (n + 1))
            term = nxt
    return total, common


def taylor(tag, hole, launch, gain, exposure, *, native, phase=0, order=ORDER):
    """Bound position and exchange readings of a localized or quadrature launch.

    The quadrature launch is (|launch> + phase*i*|launch+1>)/sqrt(2).
    """
    initial = {(launch, hole): (1, 0)}
    if phase:
        initial[(launch + 1, hole)] = (0, phase)
    norm_squared = 1 + phase**2
    total, common = advance(initial, tag, gain, exposure, native=native, order=order)
    scale = common**2 * norm_squared
    positions = [0]*SIZE
    exchange = sector = 0
    for (lift, vacancy), (a, b) in total.items():
        weight = a*a + b*b
        positions[lift % SIZE] += weight
        if lift % SIZE in (4, 5) and vacancy not in (4, 5):
            sector += weight
        if lift % SIZE == 4 and vacancy != 5:
            c, d = total.get((lift + 1, vacancy), (0, 0))
            exchange += 2*(a*c + b*d)
    # Each row has at most four off-diagonal elements of magnitude 1/2.
    norm = Q(2) + (abs(2*gain*(load(tag)-1) - Q(1, 2)) if hole >= 0 else 0)
    tail = (norm * exposure)**(order + 1) / factorial(order + 1)
    error = tail * (2 + tail)
    require(abs(Q(sum(positions), scale) - 1) <= error, "Probability outside the norm bound")
    return [Q(v, scale) for v in positions], Q(exchange, scale), error, Q(sector, scale)


def bins(value, error):
    lo, hi = SCALE * (value - error), SCALE * (value + error)
    return [lo.__floor__(), hi.__ceil__()]


def field_meter():
    observed = {}
    domain_max = Q(16)
    slope_intervals = []
    for tag in TAGS:
        readings = []
        for sign in (-1, 1):
            _, x, tail, _ = taylor(tag, 0, 4, Q(KAPPA), STEP, native=True, phase=sign)
            sample = bins(x, tail)
            readings.append(sample)
        low, high = readings
        # Conjugate launches measure the odd part in time for a real H and X.
        # The third derivative is bounded by (2*||H||)^3 for ||X|| <= 1.
        norm_bound = 2 + max(Q(1, 2), abs(2*domain_max*(load(tag)-1) - Q(1, 2)))
        trunc = (2*norm_bound)**3 * STEP**2 / 6
        rates = [Q(high[0]-low[1], 2*SCALE)/STEP - trunc,
                 Q(high[1]-low[0], 2*SCALE)/STEP + trunc]
        slope_intervals.append(rates)
        observed[str(tag)] = dict(minus=low, plus=high, slope_bounds=bins(sum(rates)/2, (rates[1]-rates[0])/2))
    lower = (slope_intervals[1][0] - slope_intervals[0][1])/2
    upper = (slope_intervals[1][1] - slope_intervals[0][0])/2
    estimate = Q(round(1000*(lower + upper)/2), 1000)
    require(0 <= lower <= KAPPA <= upper <= domain_max, "Measured gain excludes the material calibration")
    return observed, estimate, max(abs(lower - estimate), abs(upper - estimate)), [str(lower), str(upper)]


def finite_counts(records):
    """Conditional finite-shot check on instruments with fixed booked exposures."""
    rng = np.random.default_rng(2026120426)
    shots = 2**22
    time = Q(1, 32)
    _, x, error, sector = taylor(6, 0, 4, Q(KAPPA), time, native=True, phase=1)
    probabilities = [(sector + x)/2, (sector - x)/2, 1 - sector]
    counts = rng.multinomial(shots, [float(p) for p in probabilities]).tolist()
    mean = Q(counts[0] - counts[1], shots)
    # Each outcome is +1, -1 or 0. Hoeffding for [-1,1] gives
    # 2 exp(-N*(1/500)^2/2). Enclose numerical probability errors as well.
    radius = Q(1, 500) + 2*error + Q(1, 10**14)
    pending = [(Q(0), Q(16))]
    admitted = []
    while pending:
        lo, hi = pending.pop()
        mid = (lo + hi)/2
        _, predicted, trunc, _ = taylor(6, 0, 4, mid, time, native=False, phase=1, order=18)
        if abs(predicted - mean) > radius + trunc + 4*time*(hi - mid):
            continue
        if hi-lo <= Q(1, 64):
            admitted.append((lo, hi))
        else:
            pending.extend(((lo, mid), (mid, hi)))
    require(any(a <= KAPPA <= b for a,b in admitted), "Finite-shot instrument excludes the native gain")
    site_counts = []
    for tag in TAGS:
        for vacancy in ("0", "1"):
            record = next(r for r in records if r["tag"] == tag and r["launch"] == 4
                          and r["exposure"] == "1/4" and r["vacancy_probability"] == vacancy)
            # Use mid-bin probabilities normalized on the six exhaustive positions.
            weights = np.array([a+b for a,b in record["position_bins"]], dtype=float)
            site_counts.append(rng.multinomial(shots, weights/weights.sum()).tolist())
    contrast = Q(site_counts[3][5] - site_counts[2][5] - site_counts[1][5] + site_counts[0][5], shots)
    bound = 4*(Q(1, 1000) + Q(1, 10**10))
    require(contrast + bound < 0, "Held counts fail to resolve composition dependence")
    return dict(shots_per_arm=shots, seed=2026120426, phase_exposure=str(time),
                plus_minus_outside=counts, gain_hull=[str(min(a for a,b in admitted)), str(max(b for a,b in admitted))],
                position_arm_order=["5 blank", "5 transferred", "6 blank", "6 transferred"],
                position_counts=site_counts, differential_station_5_bounds=[str(contrast-bound), str(contrast+bound)],
                simultaneous_coverage_at_least="99/100")


def experiment():
    chart = wiring()
    preparations = contact_preparations()
    for tag in TAGS:
        launch = swap_term(tag, UPPER, 0)
        require((launch.left, launch.right, launch.flux) == (UPPER, tag, 3),
                "The two reserve installations have different launches")
    observed, estimate, uncertainty, bracket = field_meter()
    records = []
    for launch in (4, 5):
        for time in (Q(1, 8), Q(1, 4)):
            for tag in TAGS:
                options = {}
                for vacancy in (-1, 0):
                    native, _, tail, _ = taylor(tag, vacancy, launch, Q(KAPPA), time, native=True)
                    forecast, _, err, _ = taylor(tag, vacancy, launch, estimate, time, native=False)
                    # The centred forecast has gain derivative 2*(load(tag)-1)
                    # on adjacent configurations with an exposed vacancy.
                    spread = err + (4*time*uncertainty*abs(load(tag)-1) if vacancy == 0 else 0)
                    require(all(abs(x-y) <= tail + spread for x, y in zip(native, forecast, strict=True)),
                            "Held position misses the inferred response")
                    options[vacancy] = native, tail, forecast, spread
                for transfer in sorted(set(map(Q, preparations.values()))):
                    blank, active = options[-1], options[0]
                    def mix(index):
                        return [(1-transfer)*x + transfer*y for x,y in zip(blank[index], active[index], strict=True)]
                    tail = (1-transfer)*blank[1] + transfer*active[1]
                    width = (1-transfer)*blank[3] + transfer*active[3]
                    records.append(dict(launch=launch, exposure=str(time), tag=tag, vacancy_probability=str(transfer),
                                        position_bins=[bins(x, tail) for x in mix(0)],
                                        predicted_bins=[bins(x, width) for x in mix(2)]))
    return dict(chart=chart, units_per_bin=f"1/{SCALE}", calibration_exposure=str(STEP),
                mouth_vacancy_by_guard_and_prior_exposure=preparations,
                phase_readings=observed, gain_bounds=bracket, predicted_gain=str(estimate),
                positions=records, finite_counts=finite_counts(records))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = experiment()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    else:
        require(matches(RECEIPT, result), "Post-contact material receipt differs")
    print("Verified the post-contact phase calibration and both held launch stations.")
