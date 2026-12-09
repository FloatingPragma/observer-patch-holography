"""Release an exterior colour stock beside two spectrally identical material sources."""

import argparse
from collections import deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
import json
from math import factorial, isqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from ..tagged_mass_response import measure
from . import passive


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "external-probe.json"
INNER, OUTER = measure.stage.REFERENCE[1], 1597150002
ACTION = 2
CLOCK_RANGE = (0, 3)
SHOTS = 2**29
SEED = 26080931


def launch(word):
    """Make one dressed exchange of the first colour with the exterior vacancy."""
    positions, packed = word
    fields = {(a, b): q for a, b, q in packed}
    bond = tuple(sorted((INNER, OUTER)))
    if positions[0] != INNER or OUTER in positions or INNER > OUTER:
        raise ValueError("The launch requires the original first colour on the positive port")
    term = measure.swap_term(1, 0, fields.get(bond, 0))
    if (term.amplitude, term.left, term.right, term.flux) != (1, 0, 1, -1):
        raise ArithmeticError("The colour source left a different current")
    fields[bond] = term.flux
    return (OUTER, *positions[1:]), tuple(sorted((a, b, f) for (a, b), f in fields.items()))


def native_columns(words, graph, sites):
    """Close the 504 field-dressed words and check one word per triple of stock positions."""
    triples = list(permutations(sorted(sites), 3))
    indices = {k: i for i, k in enumerate(triples)}
    def index(word):
        z = word[0]
        return indices[z[0], z[3], z[4]]

    active = {u: [v for v in neighbours if u in sites and v in sites]
              for u, neighbours in graph.items()}
    if sum(map(len, active.values())) != 16 or OUTER not in active[INNER] or measure.BIRTH not in active[INNER]:
        raise ValueError("Expected the six source bonds plus guide and bridge")
    acts = measure.generator(active)
    tagged = {index(words[0]): words[0]}
    frontier = deque([words[0]])
    columns = [None]*len(triples)
    while frontier:
        word = frontier.popleft()
        load, odd, _, moved = acts(word)
        neighbors = []
        for other in moved:
            i = index(other)
            if i in tagged:
                if tagged[i] != other:
                    raise ArithmeticError("A second electric dressing or mobile spectator reached the same triple")
            else:
                tagged[i] = other
                frontier.append(other)
            neighbors.append(i)
        columns[index(word)] = [int(2*(load+odd)), *sorted(neighbors)]
    if len(tagged) != 504 or any(tagged[index(w)] != w for w in words):
        raise ArithmeticError("The four probe launches do not share the full dressed tree")
    if any(i not in columns[j][1:] for i, c in enumerate(columns) for j in c[1:]):
        raise ArithmeticError("The exchange does not have a dressed inverse")
    return triples, [index(w) for w in words], columns


def guide_matrix(triples, sites, graph, load_gain, open_bridge):
    """Independently book the chosen links on the already certified tree of dressed words."""
    edges = [(a, b) for a in sites for b in graph[a] if b in sites and a < b]
    bridge = tuple(sorted((INNER, measure.BIRTH)))
    if not open_bridge:
        edges.remove(bridge)
    indices = {p: i for i, p in enumerate(triples)}
    cols = []
    for positions in triples:
        diag, neighbors = 0, []
        for a, b in edges:
            if a in positions or b in positions:
                diag += 2*load_gain*((a in positions) != (b in positions)) + 1
                moved = tuple(b if u == a else a if u == b else u for u in positions)
                neighbors.append(indices[moved])
        cols.append([diag, *sorted(neighbors)])
    return cols


def check_clock_factorization(columns, triples, collider):
    """Verify every reachable shuttered column is a source column plus an isolated guide."""
    sites = collider["sites"]
    pairs = [(sites[lower],sites[upper]) for lower,upper in collider["pairs"]]
    index = {triple: i for i,triple in enumerate(triples)}
    for colour, opposite in ((INNER, OUTER), (OUTER, INNER)):
        for i,(lower,upper) in enumerate(pairs):
            neighbors = [index[opposite,upper,lower]]
            for j in collider["chamber_exchanges"][i]:
                lower_j,upper_j = pairs[j]
                neighbors.append(index[colour,upper_j,lower_j])
            # Twice the isolated guide is [[17,-1],[-1,17]]. The common 8-unit
            # load drops out of its endpoint probability on either source arm.
            if columns[index[colour,upper,lower]] != [
                    17+collider["chamber_twice_diagonal"][i], *sorted(neighbors)]:
                raise ArithmeticError("The reference guide failed to factor from the source chamber")


def advance(columns, vector, shift):
    # Columns are symmetric. Each off-diagonal entry represents one full dressed exchange.
    return [(diag-shift)*vector[i] - sum(vector[j] for j in destinations)
            for i, (diag, *destinations) in enumerate(columns)]


def arrival(columns, openings, admitted, real_pair=False):
    """Enclose two opposite phase preparations at action 2 using integer Taylor amplitudes."""
    # A shift contributes only a common phase. The exponent is -i(2H - shift)
    # at action 2. Bound its spectral radius by the absolute row sums.
    max_eigen = max(c[0]+len(c)-1 for c in columns)
    if any(c[0]-len(c)+1 < 0 for c in columns):
        raise ValueError("The material lower bound is negative")
    shift = (max_eigen+1)//2
    radius = max(abs(c[0]-shift)+len(c)-1 for c in columns)
    degree = 0
    remainder = Q(radius)
    while remainder > Q(1, 10**17):
        degree += 1
        remainder *= Q(radius, degree+1)
    denominator = factorial(degree)
    amplitudes = []
    for start in openings:
        vector = [int(i == start) for i in range(len(columns))]
        real, imag = [0]*len(columns), [0]*len(columns)
        for k in range(degree+1):
            part = imag if k%2 else real
            coefficient = (1 if k%4 in (0, 3) else -1)*(denominator//factorial(k))
            for i, weight in enumerate(vector):
                part[i] += coefficient*weight
            if k < degree:
                vector = advance(columns, vector, shift)
        amplitudes.append((real, imag))
    (a, b), (c, d) = amplitudes
    probs, slopes = [], []
    selected = set(admitted)
    boundary = [(i,j) for i in admitted for j in columns[i][1:] if j not in selected]
    currents = [sum((j in selected) != (i in selected) for j in c[1:]) for i,c in enumerate(columns)]
    # Absolute row sums bound ||i[H,P]||. A second commutator costs at most
    # the spectral diameter. This bound applies throughout the whole clock interval.
    velocity_norm = Q(max(currents),2)
    acceleration_norm = Q(max_eigen,2)*velocity_norm
    norm_error = remainder*(2+remainder)
    for sign in (1, -1):
        if real_pair:
            x = [r+sign*s for r,s in zip(a,c,strict=True)]
            y = [r+sign*s for r,s in zip(b,d,strict=True)]
        else:
            x = [r-sign*s for r,s in zip(a,d,strict=True)]
            y = [r+sign*s for r,s in zip(b,c,strict=True)]
        probs.append(Q(sum(x[i]**2+y[i]**2 for i in admitted), 2*denominator**2))
        expectation = Q(sum(y[i]*x[j]-x[i]*y[j] for i,j in boundary), 2*denominator**2)
        slopes.append(abs(expectation)+norm_error*velocity_norm)
    return probs, norm_error, degree, slopes, acceleration_norm


def first_current_term(columns, openings, admitted):
    """Calculate the odd Taylor coefficients of P(+i)-P(-i) directly at release."""
    order = 11
    legs = []
    for start in openings:
        vector = [int(i == start) for i in range(len(columns))]
        terms = []
        for _ in range(order+1):
            terms.append([vector[i] for i in admitted])
            vector = advance(columns, vector, 0)
        legs.append(terms)
    for n in range(1, order+1, 2):
        coefficient = Q(0)
        for j in range(n+1):
            k = n-j
            sign = 1 if (j-k)%4 == 1 else -1
            dot = sum(x*y for x,y in zip(legs[0][j],legs[1][k],strict=True))
            coefficient -= Q(2*sign*dot, 2**n*factorial(j)*factorial(k))
        if coefficient:
            return [n, str(coefficient)]
    return None


def independent_probabilities(columns, initial, admitted, action=ACTION):
    row, col, values = [], [], []
    for i, (diag, *neighbors) in enumerate(columns):
        row.extend([i, *neighbors])
        col.extend([i]*(1+len(neighbors)))
        values.extend([diag, *([-1]*len(neighbors))])
    twice = coo_matrix((values, (row,col)), shape=(len(columns),)*2).tocsr()
    evolved = expm_multiply(-1j*(action/2)*twice, initial)
    return np.sum(np.abs(evolved[admitted])**2, axis=0)


def interval(lo, hi, scale=10**11):
    endpoints = [(lo*scale//1)/scale, -((-hi*scale)//1)/scale]
    if not Q(str(endpoints[0])) <= lo <= hi <= Q(str(endpoints[1])):
        raise ArithmeticError("The published decimal interval does not enclose its rational endpoints")
    return endpoints


def count_error(cap, err, shots=SHOTS):
    # Ten binary cohorts. Two-sided Bernstein with x=8 gives simultaneous
    # failure <=20 exp(-8). The cap bounds the generated probabilities.
    q = 16*cap/shots
    grid = 2**60
    return Q(isqrt(q.numerator*grid**2//q.denominator)+1, grid) + Q(16, 3*shots)+err+Q(1,2**52)


def clock_interval(count, halfwidth, shots=SHOTS, *, open_booking, shutter_booking):
    """Invert the shuttered guide on its commissioned first swing, 0 <= t <= 3."""
    if open_booking != shutter_booking or not CLOCK_RANGE[0] <= open_booking <= CLOCK_RANGE[1]:
        raise ValueError("Clock transfer requires matched bookings on the commissioned first swing")
    if type(shots) is not int or shots <= 0 or type(count) is not int or not 0 <= count <= shots or halfwidth < 0:
        raise ValueError("The shutter needs a complete binary bank and a nonnegative allowance")

    def clock(t):
        # Alternating Taylor enclosure for (1-cos(t))/2 on this branch.
        center = sum((-1)**(j+1)*t**(2*j)/factorial(2*j) for j in range(1,13))/2
        return center, center+t**26/(2*factorial(26))
    observed = Q(count, shots)
    lower_target, upper_target = observed - halfwidth, observed + halfwidth
    start, end = map(Q, CLOCK_RANGE)
    start_prob, end_prob = clock(start), clock(end)
    if upper_target < start_prob[0] or lower_target > end_prob[1]:
        raise ValueError("The reference hand left its monotone aperture")

    result = []
    for lower, target in ((True, lower_target), (False, upper_target)):
        # The commissioned interval also constrains the inverse confidence set.
        if lower and target <= start_prob[1]:
            result.append(start)
            continue
        if not lower and target >= end_prob[0]:
            result.append(end)
            continue
        lo, hi = (t*10**6 for t in CLOCK_RANGE)
        while hi-lo>1:
            mid = (lo+hi)//2
            bounds = clock(Q(mid, 10**6))
            if bounds[1 if lower else 0] < target:
                lo = mid
            else:
                hi = mid
        result.append(Q(lo if lower else hi, 10**6))
    return result


def shutter_extra_turn(columns, opening, admitted, coherent, booked):
    """Enclose the open guide after one unresolved full turn of its shutter clock."""
    # 3.1415926535 < pi < 3.1415926536, so this rational exposure is
    # within 10^-9 of 2+2*pi. The shutter probability is exactly periodic.
    aliased = Q(8283185307, 10**9)
    if ACTION != 2 or not CLOCK_RANGE[0] <= ACTION <= CLOCK_RANGE[1] < aliased:
        raise ValueError("The extra turn must lie outside the commissioned first swing")
    steps, degree, grid = 128, 24, 2**64
    step = aliased/(2*steps)  # columns are twice the material generator
    shift = (max(row[0]+len(row)-1 for row in columns)+1)//2
    radius = step*max(abs(row[0]-shift)+len(row)-1 for row in columns)
    if radius >= 3:
        raise ArithmeticError("The alias Taylor segment exceeds its error budget")
    # Horner evaluation of the short unitary Taylor polynomial. Every rounded
    # complex vector adds at most sqrt(2*n)/(2*grid) in Euclidean norm.
    # Horner propagates these errors by at most exp(radius)<21. Unitarity
    # adds segment errors; both unnormalised input vectors stay below norm 2.
    tail = radius**(degree+1)/factorial(degree+1)
    delta = steps*(2*tail+21*Q(isqrt(2*len(columns))+1, 2*grid))
    if delta >= Q(1, 4):
        raise ArithmeticError("Cannot bound the intermediate vector norms by two")
    selected = set(admitted)
    rate = Q(max(sum((i in selected)!=(j in selected) for j in c[1:])
                 for i,c in enumerate(columns)), 2)
    err = delta*(2+delta)+rate*Q(1, 10**9)
    numeric = independent_probabilities(columns, coherent, admitted, 2+2*np.pi)
    bounds = []
    for sign, check in zip((1,-1), numeric, strict=True):
        real = [grid*int(i == opening[0]) for i in range(len(columns))]
        imag = [sign*grid*int(i == opening[1]) for i in range(len(columns))]
        for _ in range(steps):
            a, b = real, imag
            for k in range(degree, 0, -1):
                den = k*step.denominator
                da, db = advance(columns,b,shift), advance(columns,a,shift)
                a = [u+(step.numerator*v+den//2)//den for u,v in zip(real,da,strict=True)]
                b = [u+(-step.numerator*v+den//2)//den for u,v in zip(imag,db,strict=True)]
            real, imag = a, b
        p = Q(sum(real[i]**2+imag[i]**2 for i in admitted), 2*grid**2)
        if not p-err <= Q(float(check)) <= p+err:
            raise ArithmeticError("The independent extra-turn propagation misses its enclosure")
        bounds.append((p-err,p+err))
    lo, hi = bounds[0][0]-bounds[1][1], bounds[0][1]-bounds[1][0]
    if not hi < 0 < booked:
        raise ArithmeticError("The open guide did not reverse its phase contrast after a shutter turn")
    return dict(action="2+2*pi", shutter_probability="sin(1)^2",
                open_return_bounds=[interval(*b) for b in bounds], open_contrast=interval(lo,hi))


def timed_contrast(probs, slopes, acceleration, err, times):
    variations = []
    for (lo, hi), slope in zip(times, slopes, strict=True):
        if not lo <= ACTION <= hi:
            raise ArithmeticError("An exterior reference did not recover its booked action")
        dt = max(ACTION-lo, hi-ACTION)
        variations.append(err+slope*dt+acceleration*dt**2/2)
    diff = probs[0]-probs[1]
    if diff <= sum(variations):
        raise ArithmeticError("Independent exterior clock uncertainties hide the sign of the comparison")
    return interval(diff-sum(variations),diff+sum(variations))


def real_mixtures(columns, opening, admitted, full, before, launched, shutter, rng):
    # Randomly use either park/birth or park/side. The two mixtures change
    # the parity signs in opposite directions, leaving their mean work fixed.
    curves = [arrival(columns, [opening[0],opening[j]], admitted, real_pair=True)
              for j in (1,2)]
    probabilities = [(curves[0][0][i]+curves[1][0][1-i])/2 for i in (0,1)]
    err = max(c[1] for c in curves)
    exact_means = []
    for words in (before, launched):
        diag = []
        for w in words[:3]:
            load, odd, _, moved = full(w)
            diag.append(load+odd)
            if w != words[0] and words[0] not in moved:
                raise ValueError("Both parity contributions must have the same -1/2 exchange element")
        exact_means.append((2*diag[0]+diag[1]+diag[2])/4)
    shots = 2**31
    cap = Q(1,64)
    if any(not 0 < p-err <= p+err < cap for p in probabilities):
        raise ArithmeticError("The real source mixtures exceed the declared counting cap")
    counts = [int(rng.binomial(shots, float(p))) for p in probabilities]
    error = count_error(cap,err,shots)
    observed = Q(counts[0]-counts[1],shots)
    if (observed <= 2*error or any(abs(Q(k,shots)-p)>error
                                  for k,p in zip(counts,probabilities,strict=True))):
        raise ArithmeticError("The current-free preparations do not resolve the predicted difference")
    diff = probabilities[0]-probabilities[1]
    clock_p, clock_err, shutter_booking = shutter
    clock_counts = [int(rng.binomial(shots, float(clock_p))) for _ in probabilities]
    times = [clock_interval(k,count_error(Q(1),clock_err,shots),shots,
                            open_booking=ACTION,shutter_booking=shutter_booking) for k in clock_counts]
    slopes = [(curves[0][3][i]+curves[1][3][1-i])/2 for i in (0,1)]
    return dict(other_neutral_site=before[2][0][3], original_material_mean=str(exact_means[0]),
                after_launch_material_mean=str(exact_means[1]), shots_per_bank=shots,
                probability_bounds=[interval(p-err,p+err) for p in probabilities],
                arrived=counts, other=[shots-k for k in counts],
                signed_fraction=interval(observed-2*error,observed+2*error),
                predicted_contrast=interval(diff-2*err,diff+2*err),
                shutter_clock_arrived=clock_counts, shutter_clock_other=[shots-k for k in clock_counts],
                shutter_clock_actions=[interval(lo,hi,10**6) for lo,hi in times],
                independent_clock_contrast=timed_contrast(probabilities, slopes, curves[0][4], err, times))


def read(camera):
    raw = json.loads(measure.DATA.read_bytes())
    if (raw["release"], raw["run"], raw["manifest_sha256"], raw["camera_sha256"]) != (
            measure.RELEASE, measure.RUN, measure.MANIFEST, passive.CAMERA):
        raise ValueError("The original charge chamber belongs to another release")
    sites = [*raw["aperture_endpoint_order"], INNER, OUTER]
    rows, graph = passive.camera_neighbours(camera, set(sites) | set(measure.stage.REFERENCE))
    variants = measure.prepare(rows, graph)
    names = ["park", str(measure.BIRTH), *(str(u) for u in sorted(set(graph[measure.PARTNER])-{measure.BIRTH}))]
    inputs = [variants[k] for k in names]
    launches = list(map(launch, inputs))
    full = measure.generator(graph)
    def energy(words):
        terms = [full(w) for w in words]
        if words[0] not in terms[1][3] or words[1] not in terms[0][3]:
            raise ValueError("The two phase standards need reciprocal neutral exchange")
        return (sum(x[0]+x[1] for x in terms[:2])/2, [x[2] for x in terms])
    before, initial_electric = energy(inputs)
    after, final_electric = energy(launches)
    if (before != Q(139,2) or len(set(initial_electric)) != 1 or len(set(final_electric)) != 1
            or final_electric[0]-initial_electric[0] != Q(1,18)):
        raise ArithmeticError("The colour launch did not supply the same electric work")
    triples, opening, native = native_columns(launches, graph, sites)
    fingerprint = sha256(json.dumps(native, separators=(",",":")).encode()).hexdigest()
    admitted = [i for i, pos in enumerate(triples) if pos[0] == INNER]
    collider = json.loads(passive.SOURCE.read_bytes())
    guide = collider["guide"]
    if raw["aperture_endpoint_order"] != collider["sites"]:
        raise ValueError("The archived endpoints do not match the ordered Collider chamber")
    sharp = np.zeros((len(native), len(names)), dtype=complex)
    for i, index in enumerate(opening):
        sharp[index, i] = 1
    sharp_probs = independent_probabilities(native, sharp, admitted)
    basis_indices = [names.index("park" if u == measure.PARTNER else str(u)) for u in collider["neutral_basis"]]
    if (guide["columns_sha256"] != fingerprint or guide["basis_size"] != len(native)
            or guide["sites"] != sorted(sites) or guide["bonds"] != sorted(
                [a,b] for a in sites for b in graph[a] if a<b and b in sites)
            or guide["opening_indices"] != [opening[j] for j in basis_indices]
            or (guide["launch"], guide["launch_current"], guide["watched_stock"],
                guide["receiver"], guide["action"]) != ([INNER, OUTER], -1, 1, INNER, ACTION)
            or any(abs(sharp_probs[j]-float(p))>6e-13 for j,p in
                   zip(basis_indices,guide["return_probabilities"],strict=True))):
        raise ArithmeticError("The exterior guide disagrees with the Collider's launch or return readings")
    coherent = np.column_stack([(sharp[:,0] + sign*1j*sharp[:,1])/np.sqrt(2) for sign in (1,-1)])
    rng = np.random.default_rng(SEED)
    panels = {}
    native_curve = None
    for name, gain, bridge, cap in [("native", 8, True, Q(1,64)),
                                     ("shutter", 8, False, Q(1)),
                                     ("half_load", 4, True, Q(1,16))]:
        cols = guide_matrix(triples, sites, graph, gain, bridge)
        if name == "native" and cols != native:
            raise ArithmeticError("The positional reduction lost a dressed transition")
        if not bridge:
            check_clock_factorization(cols, triples, collider)
        probabilities, err, degree, slopes, acceleration = arrival(cols, opening[:2], admitted)
        numeric = independent_probabilities(cols, coherent, admitted)
        if max(abs(x-float(p)) for x,p in zip(numeric, probabilities, strict=True)) > 1e-12:
            raise ArithmeticError("Sparse exponential misses the rational calculation")
        if any(not 0 < p-err <= p+err < cap for p in probabilities):
            raise ArithmeticError("The predeclared detector cap fails")
        counts = [int(rng.binomial(SHOTS,float(p))) for p in probabilities]
        error = count_error(cap,err)
        observed = Q(counts[0]-counts[1],SHOTS)
        predicted = probabilities[0]-probabilities[1]
        if any(abs(Q(k,SHOTS)-p)>error for p,k in zip(probabilities,counts,strict=True)):
            raise ArithmeticError("The held guide counts miss the forecast")
        if bridge and observed <= 2*error:
            raise ArithmeticError("The held colour probe did not resolve the source current")
        leading = first_current_term(cols,opening[:2],admitted)
        if bridge and leading != [5, str(Q(gain,96))]:
            raise ArithmeticError("The leading source-current coefficient changed")
        if not bridge and (predicted or leading is not None or abs(observed)>2*error):
            raise ArithmeticError("An isolated guide distinguished the source phases")
        panels[name] = dict(load_gain=gain, source_probe_contact=bridge, booked_action=ACTION,
                            first_current_coefficient=leading, degree=degree,
                            probability_bounds=[interval(p-err,p+err) for p in probabilities],
                            count_error_upper=interval(0,error)[1],
                            arrived=counts, other=[SHOTS-k for k in counts],
                            signed_fraction=interval(observed-2*error,observed+2*error),
                            predicted_contrast=interval(predicted-2*err,predicted+2*err))
        if name == "native":
            native_curve = probabilities, slopes, acceleration, err
        if name == "shutter":
            # With only the guide bond active its free probability is sin²(t/2).
            # Each corresponding source cohort has its own exterior reference.
            times = [clock_interval(k,error,open_booking=panels["native"]["booked_action"],
                                    shutter_booking=panels["shutter"]["booked_action"]) for k in counts]
            shutter = probabilities[0], err, panels["shutter"]["booked_action"]
    probs, slopes, acceleration, err = native_curve
    real_panel = real_mixtures(native, opening, admitted, full, inputs, launches, shutter, rng)
    # On a fresh copy an isolated pi/2 exchange reads even the direction of
    # the current: the birth amplitude is (i + sign*i)/2 up to a common phase.
    # The source words are precisely the two real dressed inputs verified above.
    local_birth = [(1+sign)**2//4 for sign in (1,-1)]
    return dict(release=measure.RELEASE, run=measure.RUN, manifest_sha256=measure.MANIFEST,
                camera_sha256=passive.CAMERA, neutral_home=measure.PARTNER, neutral_alternative=measure.BIRTH,
                lower_charge=measure.ROOT, colour_stock=1, launch_from=INNER, launch_to=OUTER,
                detector=INNER, sites=sites, dressed_columns=len(native), columns_sha256=fingerprint,
                source_phase_order=["+i","-i"], local_quarter_turn_birth_probabilities=local_birth,
                original_material_mean=str(before),
                after_launch_material_mean=str(after), electric_launch_work=str(final_electric[0]-initial_electric[0]),
                booked_contact_action=ACTION, shots_per_bank=SHOTS, seed=SEED, readings=panels,
                shutter_clock=dict(allowed_action=list(CLOCK_RANGE),
                    transfer_premise="Each shuttered reference and its matching open cohort share one repeatable material action.",
                    extra_turn=shutter_extra_turn(native,opening[:2],admitted,coherent,probs[0]-probs[1]-2*err)),
                real_equal_work_mixtures=real_panel,
                shutter_clock_actions=[interval(lo,hi,10**6) for lo,hi in times],
                independent_clock_contrast=timed_contrast(probs, slopes, acceleration, err, times))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--camera", type=Path, required=True)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = (json.dumps(read(args.camera), indent=2, allow_nan=False)+"\n").encode()
    if args.verify:
        if result != RECEIPT.read_bytes():
            raise SystemExit("Different exterior source/probe readings")
    else:
        RECEIPT.write_bytes(result)
