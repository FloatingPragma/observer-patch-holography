"""Calibrate charge arrivals on the seven-owner tree using all reachable dressed words."""

from collections import deque
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import json
from math import factorial

from . import measure, source_patch


ACTION = Q(1, 2)
DEGREE = 72


def contact_column(word, bonds):
    """Twice the material generator on the six selected contacts, with electric gain zero."""
    positions, packed = word
    stocks = {u: label for label, u in enumerate(positions, 1)}
    fields = {(a,b): f for a,b,f in packed}
    diagonal = 0
    exchanges = []
    for a,b in bonds:
        x, y = stocks.get(a, 0), stocks.get(b, 0)
        if x == y:
            continue
        diagonal += 16*int(bool(x) != bool(y)) + 1
        term = measure.swap_term(x, y, fields.get((a,b),0))
        if (term.left, term.right, term.amplitude) != (y, x, 1):
            raise ValueError("The charged chamber needs a full native exchange")
        moved = tuple(b if u == a else a if u == b else u for u in positions)
        after = fields.copy()
        if term.flux:
            after[a,b] = term.flux
        else:
            after.pop((a,b), None)
        exchanges.append((moved, tuple(sorted((u,v,f) for (u,v),f in after.items()))))
    return diagonal, exchanges


def chamber(opening, bonds, sites):
    """Follow all exchanges until closure; verify that no field path or spectator is lost."""
    todo = deque([opening])
    index = {opening: 0}
    columns = []
    while todo:
        word = todo.popleft()
        diagonal, exchanged = contact_column(word, bonds)
        neighbours = []
        for other in exchanged:
            if other not in index:
                index[other] = len(index)
                todo.append(other)
            neighbours.append(index[other])
        columns.append((diagonal, neighbours))
        if len(index) > 42:
            raise ValueError("The six-contact chamber resolves additional dressed outcomes")
    pairs = {(lower, upper) for lower in sites for upper in sites if lower != upper}
    actual = {(w[0][4],w[0][3]) for w in index}
    if len(index) != 42 or actual != pairs or any(w[0][:3] != opening[0][:3] for w in index):
        raise ValueError("The charge chamber failed to close on the 42 dressed tag positions")
    for i, (diagonal, neighbours) in enumerate(columns):
        if (len(set(neighbours)) != len(neighbours) or
                any(i not in columns[j][1] for j in neighbours)):
            raise ValueError("An exchange column lacks its unique inverse")
        # All eigenvalues of 2H are in [0,108] by the symmetric row-sum bounds.
        if diagonal-len(neighbours) < 0 or diagonal+len(neighbours) > 108:
            raise ValueError("The complete chamber exceeds the declared material spectrum")
    return index, columns


def charge_probabilities(index, columns, opening, sites, action):
    """Compute a rational Taylor centre for every charge site and a common probability error."""
    # At action t the centered generator is (2H-54)/2. A scalar phase drops
    # out of every sharp charge probability. All powers below are integral.
    size = len(index)
    vector = [0]*size
    vector[index[opening]] = 1
    base = 2*action.denominator
    denominator = factorial(DEGREE) * base**DEGREE
    amplitudes = [[0,0] for _ in range(size)]
    for k in range(DEGREE+1):
        coefficient = action.numerator**k * (denominator // (factorial(k)*base**k))
        if k % 4 in (1,2):
            coefficient = -coefficient
        for j, value in enumerate(vector):
            amplitudes[j][k % 2] += coefficient * value
        following = [0]*size
        for j, (diagonal, neighbours) in enumerate(columns):
            following[j] += (diagonal-54)*vector[j]
            for dest in neighbours:
                following[dest] -= vector[j]
        vector = following
    squared = dict.fromkeys(sites, 0)
    for word, i in index.items():
        real, imag = amplitudes[i]
        squared[word[0][4]] += real**2 + imag**2
    # Taylor's integral remainder on the real spectrum uses |exp(-ix)|=1.
    error = (27*action)**(DEGREE+1) / factorial(DEGREE+1)
    radius = error*(2+error)
    return {u:(Q(n,denominator**2), radius) for u,n in squared.items()}


def count_allowance(record, n_sources, n_sites):
    """Reconstruct the archived familywise 99% Hoeffding radius before rounding."""
    shots = record["shots_per_panel"]
    if type(shots) is not int or shots != measure.SHOTS:
        raise ValueError("The archived chamber has the wrong number of copies per bank")
    # Bernhard counts all seven endpoints at each of two actions for all four
    # preparations. The public receipt rounds their common radius to ten decimals.
    bins = n_sources*len(measure.TIMES)*n_sites
    with localcontext() as ctx:
        ctx.prec = 50
        radius = (Decimal(200*bins).ln() / (2*shots)).sqrt()
        if record["simultaneous_99_halfwidth"] != Q(round(radius, 10)):
            raise ValueError("The archived chamber disagrees with its simultaneous count allowance")
        return Q(radius.next_plus())


def check_panel(panel, probabilities, sites, allowance):
    counts = panel["endpoint_counts"]
    if (len(counts) != len(sites) or
            any(type(n) is not int or not 0 <= n <= measure.SHOTS for n in counts) or
            sum(counts) != measure.SHOTS):
        raise ValueError("The archived chamber needs one complete nonnegative integer count per endpoint")
    for owner, published, count in zip(sites, panel["forecast"], counts, strict=True):
        p, err = probabilities[owner]
        # Published numerical forecasts have twelve decimals. Allow half of a
        # printed unit plus 1e-14 for the double-precision spectral calculation.
        if not 0 <= published <= 1 or abs(p-published) > Q(51, 10**14) + err:
            raise ArithmeticError("The dressed propagation misses the archived charge calibration")
        if abs(published-Q(count, measure.SHOTS)) >= allowance:
            raise ArithmeticError("A held seven-owner count exceeds its registered allowance")


def sharp_banks(graph, words, receiver):
    """Return (probability, absolute error) per original sharp word for lower-stock arrival."""
    native_graph, variants, targets = source_patch.load_sources()
    if len(words) != 4 or set(words) != set(variants.values()):
        raise ValueError("The reader needs all four original field-dressed source words")
    # Bank order and stocks come from the enrolled camera independently of the
    # count table. A missing edge alters the Hamiltonian and voids that calibration.
    root, birth, partner = measure.ROOT, measure.BIRTH, measure.PARTNER
    sites = [root, birth, *sorted(set(native_graph[root])-{birth}),
             partner, *sorted(set(native_graph[partner])-{birth})]
    if receiver not in sites or any(graph[u] != native_graph[u] for u in sites):
        raise ValueError("The receiver or aperture differs from the original chamber")
    bonds = sorted({tuple(sorted((u,v))) for u in sites for v in graph[u] if v in sites})
    record = json.loads(measure.DATA.read_bytes(), parse_float=Q)
    if ((record["release"], record["run"], record["manifest_sha256"], record["camera_sha256"])
            != (measure.RELEASE, measure.RUN, measure.MANIFEST, source_patch.CAMERA_SHA256)):
        raise ValueError("The archived chamber uses a different release, run, manifest or camera")
    if (len(bonds) != 6 or sites != record["aperture_endpoint_order"] or
            [list(e) for e in bonds] != record["registered_bonds"]):
        raise ValueError("The six enrolled bonds are different from the measured aperture")
    if (record["cast"] != dict(charged_owner=root, natal_pair=[birth, partner], receiver_order=targets)
            or set(record["variants"]) != set(variants)):
        raise ValueError("The archived chamber uses a different source or receiver ensemble")
    allowance = count_allowance(record, len(variants), len(sites))
    index, columns = chamber(variants["park"], bonds, sites)
    if not set(words) <= index.keys():
        raise ValueError("Calibration words have different field records from this chamber")
    labels = {word: label for label,word in variants.items()}
    banks = []
    for opening in words:
        panels = record["variants"][labels[opening]]["chamber"]["measurements"]
        if sorted(Q(p["exposure"]) for p in panels) != sorted(measure.TIMES):
            raise ValueError("The archived chamber requires both booked actions on every source")
        for panel in panels:
            action = Q(panel["exposure"])
            probabilities = charge_probabilities(index, columns, opening, sites, action)
            check_panel(panel, probabilities, sites, allowance)
            if action == ACTION:
                banks.append(probabilities[receiver])
    return banks
