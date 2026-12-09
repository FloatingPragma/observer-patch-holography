"""Weigh a neutral partner's move with opposite local exchange phases and a parity reader."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from math import factorial, isqrt

import numpy as np

from . import measure
from .source_patch import load_sources


EXPOSURE = Q(1, 256)
SHOTS = 2**24
CLOCK_SHOTS = 2**28
CLOCK_REPEATS = (1, 8)
DEGREE = 4
CENTER = Q(135, 2)


def powers(acts, opening, load_gain, degree=DEGREE):
    """Apply 2(H-135/2) exactly. No projection onto the two opening words."""
    vectors = [{opening: 1}]
    for _ in range(degree):
        following = defaultdict(int)
        for word, weight in vectors[-1].items():
            load, odd, _, swapped = acts(word)
            diagonal = 2 * (load_gain * load + odd) - 135
            if diagonal.denominator != 1:
                raise ValueError("This integer propagation requires an integral doubled diagonal")
            following[word] += weight * int(diagonal)
            for other in swapped:
                following[other] -= weight
        vectors.append({word: value for word, value in following.items() if value})
    return vectors


def amplitudes(vectors, exposure):
    """Real and imaginary amplitude numerators at a shared exact denominator."""
    degree = len(vectors)-1
    scale = factorial(degree) * (2 * exposure.denominator) ** degree
    data = defaultdict(lambda: [0, 0])
    for k, vector in enumerate(vectors):
        weight = (scale * exposure**k) / (2**k * factorial(k))
        if weight.denominator != 1:
            raise ArithmeticError("Taylor terms need a common denominator")
        # (-i)^k has signs +,-,-,+.
        coeff = int(weight) * (1 if k % 4 in (0, 3) else -1)
        for word, value in vector.items():
            data[word][k % 2] += coeff * value
    return scale, data


def local_pairs(words, source, destination):
    """Pair only 4/0 outcomes. All other outcomes contribute the zero parity reading."""
    left = set()
    for positions, field in words:
        neutral = positions[3]
        if neutral == source and destination not in positions:
            left.add((positions, field))
        elif neutral == destination and source not in positions:
            left.add((positions[:3] + (source,) + positions[4:], field))
    for word in left:
        positions, field = word
        yield word, (positions[:3] + (destination,) + positions[4:], field)


def parity_probabilities(parked, moved, exposure, destination):
    scale, a = amplitudes(parked, exposure)
    _, b = amplitudes(moved, exposure)
    numerators = {(phase, parity): 0 for phase in (1, -1) for parity in (1, -1)}
    for left, right in local_pairs(a.keys() | b.keys(), measure.PARTNER, destination):
        for parity in (1, -1):
            x = [a[left][k] + parity * a[right][k] for k in (0, 1)]
            y = [b[left][k] + parity * b[right][k] for k in (0, 1)]
            for phase in (1, -1):
                # The two factors of sqrt(2) are the preparation and parity projection.
                real = x[0] - phase*y[1]
                imaginary = x[1] + phase*y[0]
                numerators[phase, parity] += real**2 + imaginary**2
    probabilities = {}
    for phase in (1, -1):
        p, m = [Q(numerators[phase, sign], 4*scale**2) for sign in (1, -1)]
        if p + m > 1:
            raise ArithmeticError("Taylor probabilities cannot be sampled on this aperture")
        probabilities[phase] = (p, m, 1-p-m)
    return probabilities


def mean_allowance(exposure):
    # 0 <= H <= 135 on the five-single sector: at most 15 incident unequal bonds,
    # each with load cost <= 8 and an exchange projector bounded by one.
    # The spectral Taylor remainder bounds the norm of the error on ANY input.
    err = (CENTER * exposure)**(DEGREE+1) / factorial(DEGREE+1)
    return 2*err + err**2  # parity observable has norm <= 1


def root_upper(x, precision=10**14):
    """Rational upper bound on a square root by integer comparison."""
    return Q(isqrt((x.numerator * precision**2)//x.denominator) + 1, precision)


def clock_interval(counts, repeats):
    if len(counts) != 2 or any(type(n) is not int or n < 0 for n in counts) or sum(counts) != CLOCK_SHOTS:
        raise ValueError("The exchange clock needs both ready and moved outcomes")
    if repeats not in CLOCK_REPEATS:
        raise ValueError("The reference hand books one or eight copies of the pulse")
    # All 20 estimates (four clock banks and sixteen parity banks) share
    # 99% coverage: log(2*20/0.01) = log(4000) < 8.30.
    error = root_upper(2*Q(83,10)/CLOCK_SHOTS) + Q(1,2**49)
    sine = Q(counts[1]-counts[0], CLOCK_SHOTS)
    # A commissioned short forward sweep of the local exchange clock: on the
    # declared [0,1/8] branch, x - x^3/6 <= sin(x) <= x. Tighten once using the
    # first upper bound. No assumed ratio of the two pulse lengths is used.
    lo, cap = sine-error, sine+error
    hi = min(Q(1,8), cap/(1-Q(1,8)**2/6))
    hi = min(hi, cap/(1-hi**2/6))
    if not 0 < lo <= hi < Q(1,8):
        raise ValueError("The clock does not resolve a positive short exposure")
    return lo/repeats, hi/repeats


def acquire_clock(rng, exposure, repeats):
    # On a single isolated native neutral/vacancy link the load is common and
    # H_ex=(I-S)/2. Preparing (|park>+i|move>)/sqrt(2) and measuring at the
    # endpoints gives P(moved)=(1+sin(t))/2. The hand is reset on separate copies.
    duration = repeats*exposure
    sine = sum((-1)**k * duration**(2*k+1) / factorial(2*k+1) for k in range(5))
    if duration**11/factorial(11) >= Q(1,2**60):
        raise ValueError("Clock Taylor accuracy is insufficient")
    moved = int(rng.binomial(CLOCK_SHOTS, float((1+sine)/2)))
    return [CLOCK_SHOTS-moved, moved]


def decode_clocks(clock_banks):
    measured = []
    for copies in clock_banks:
        bands = [clock_interval(counts,n) for counts,n in zip(copies,CLOCK_REPEATS,strict=True)]
        lo, hi = max(b[0] for b in bands), min(b[1] for b in bands)
        if lo > hi:
            raise ValueError("Single and repeated calibration pulses disagree")
        measured.append((lo,hi))
    return measured


def product_interval(left, right):
    ends = [x*y for x in left for y in right]
    return min(ends), max(ends)


def read_counts(banks, timed):
    """Infer the energy slope from two independent clock intervals and phased count banks."""
    if len(banks) != 2 or len(timed) != 2:
        raise ValueError("Two clocked exposure panels are required")
    means = []
    for pair in banks:
        phase_reads = []
        if len(pair) != 2:
            raise ValueError("Each exposure needs both preparation phases")
        for counts in pair:
            if len(counts) != 3 or any(type(n) is not int or n < 0 for n in counts) or sum(counts) != SHOTS:
                raise ValueError("An exchange-parity bank must include the complete enrolled cohort")
            phase_reads.append(Q(counts[0]-counts[1], SHOTS))
        means.append((phase_reads[0]-phase_reads[1])/2)
    # Eliminate a cubic at arbitrary measured actions t1,t2 by combining the
    # two differences with weights A=1/(t1*(1-(t1/t2)^2)) and B=(A*t1^3)/t2^3.
    (l1,h1),(l2,h2) = timed
    if not 0 < l1 <= h1 < l2 <= h2 < Q(1,8):
        raise ValueError("The two clock readings must resolve ordered distinct actions")
    a = (1/(h1*(1-(l1/h2)**2)), 1/(l1*(1-(h1/l2)**2)))
    b = (1/(h2*((h2/l1)**2-1)), 1/(l2*((l2/h1)**2-1)))
    statistical = root_upper(2*Q(83,10)/SHOTS)
    signed_means = []
    for mean, (_, upper) in zip(means,timed,strict=True):
        margin = statistical + mean_allowance(upper) + Q(1,2**49)
        signed_means.append((mean-margin, mean+margin))
    first = product_interval(a,signed_means[0])
    second = product_interval(b,signed_means[1])
    # Phase reversal reverses time for real H and real parity. Richardson cancels
    # the cubic term. The fifth derivative is bounded by the fifth power of the
    # spectral diameter via the iterated commutator on an observable of norm one.
    truncation = (a[1]*h1**5 + b[1]*h2**5) * 135**5 / factorial(5)
    return first[0]-second[1]-truncation, first[1]-second[0]+truncation


def enclosure(lo, hi, scale=10**8):
    """Outward decimal rounding for the human and machine receipt."""
    return [int(lo*scale//1)/scale, -int(-hi*scale//1)/scale]


def run():
    graph, variants, _ = load_sources()
    acts = measure.generator(graph)
    archived = json.loads(measure.DATA.read_bytes())
    paths = sorted(graph[measure.PARTNER])
    if len(paths) != 3 or set(variants) != {"park", *(str(path) for path in paths)}:
        raise ValueError("Expected the three registered neutral-partner moves")
    rng = np.random.default_rng(2026120911)
    clock_rng = np.random.default_rng(2026120912)
    clock_banks = [[acquire_clock(clock_rng,t,n) for n in CLOCK_REPEATS]
                   for t in (EXPOSURE,2*EXPOSURE)]
    measured_actions = decode_clocks(clock_banks)
    results = []
    for load_gain in (Q(1), Q(1,2)):
        base = variants["park"]
        parked = powers(acts, base, load_gain)
        for destination in paths if load_gain == 1 else [measure.BIRTH]:
            moved = variants[str(destination)]
            if moved not in acts(base)[3] or base not in acts(moved)[3] or base[1] != moved[1]:
                raise ValueError("The opening words need a live neutral exchange with common electric records")
            other = powers(acts, moved, load_gain)
            banks = []
            for exposure in (EXPOSURE, 2*EXPOSURE):
                probabilities = parity_probabilities(parked, other, exposure, destination)
                banks.append([rng.multinomial(SHOTS, [float(p) for p in probabilities[s]]).tolist()
                              for s in (1, -1)])
            lo, hi = read_counts(banks, measured_actions)
            # Reveal the independent complete load and exchange tallies after decoding.
            ref, actual = (archived["variants"][k] for k in ("park", str(destination)))
            energy = sum(weight*(Q(actual[key])-Q(ref[key])) for weight, key in
                         ((load_gain,"load"), (1,"exchange")))
            if not lo <= energy <= hi:
                raise ArithmeticError("Ramsey counts miss the independently counted source work")
            result = dict(destination=destination, load_gain=str(load_gain), counts=banks,
                          inferred_material_change=enclosure(lo,hi), independent_material_change=str(energy))
            if load_gain == 1:
                ratio = Q(actual["normalized_two_port_contrast_vs_park"])
                a, b = -Q(17,24)*hi, -Q(17,24)*lo
                if not a <= ratio <= b:
                    raise ArithmeticError("The independently withheld two-port contrast misses the forecast")
                result.update(forecast_two_port_contrast=enclosure(a,b), independent_two_port_contrast=str(ratio))
            results.append(result)
    native_upper = next(row["inferred_material_change"][1] for row in results
                        if row["destination"] == measure.BIRTH and row["load_gain"] == "1")
    reduced_lower, reduced_upper = results[-1]["inferred_material_change"]
    if not native_upper < reduced_lower < reduced_upper < 0:
        raise ArithmeticError("The reader does not distinguish the native and reduced-load work")
    return dict(
        release=measure.RELEASE,
        run=measure.RUN,
        manifest_sha256=measure.MANIFEST,
        neutral_home=measure.PARTNER,
        exposures=list(map(str, (EXPOSURE, 2*EXPOSURE))),
        clock=dict(
            link=[measure.PARTNER, measure.BIRTH],
            shots_per_bank=CLOCK_SHOTS,
            repeats=list(CLOCK_REPEATS),
            outcomes=["ready", "moved"],
            counts=clock_banks,
            inferred_actions=[enclosure(*times) for times in measured_actions],
        ),
        phase_order=["+i", "-i"],
        outcomes=["even", "odd", "complement"],
        shots_per_bank=SHOTS,
        simultaneous_confidence=0.99,
        preparations=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    payload = (json.dumps(run(), indent=2, allow_nan=False)+"\n").encode()
    path = measure.HERE / "ramsey.json"
    if args.verify:
        if payload != path.read_bytes():
            raise SystemExit("Ramsey parity counts or derived predictions differ from the receipt")
    else:
        path.write_bytes(payload)
