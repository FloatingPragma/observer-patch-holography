"""Calibrate charge arrivals on the seven-owner tree using all reachable dressed words."""

from collections import deque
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


def charge_probabilities(index, columns, opening, sites):
    """Compute a rational Taylor centre for every charge site and a common probability error."""
    # At t=1/2, exp[-it(H-27)] = exp[-i(2H-54)/4]. A scalar phase drops
    # out of every sharp charge probability. All powers below are integral.
    size = len(index)
    vector = [0]*size
    vector[index[opening]] = 1
    denominator = factorial(DEGREE) * 4**DEGREE
    amplitudes = [[0,0] for _ in range(size)]
    for k in range(DEGREE+1):
        coefficient = denominator // (factorial(k)*4**k)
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
    error = (27*ACTION)**(DEGREE+1) / factorial(DEGREE+1)
    radius = error*(2+error)
    return {u:(Q(n,denominator**2), radius) for u,n in squared.items()}


def sharp_banks(graph, words, receiver):
    """Return (probability, absolute error) per original sharp word for lower-stock arrival."""
    native_graph, variants, _ = source_patch.load_sources()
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
    if (len(bonds) != 6 or sites != record["aperture_endpoint_order"] or
            [list(e) for e in bonds] != record["registered_bonds"] or
            record["manifest_sha256"] != measure.MANIFEST):
        raise ValueError("The six enrolled bonds are different from the measured aperture")
    index, columns = chamber(variants["park"], bonds, sites)
    if not set(words) <= index.keys():
        raise ValueError("Calibration words have different field records from this chamber")
    labels = {word: label for label,word in variants.items()}
    banks = []
    for opening in words:
        probabilities = charge_probabilities(index, columns, opening, sites)
        panels = record["variants"][labels[opening]]["chamber"]["measurements"]
        (panel,) = [p for p in panels if Q(p["exposure"]) == ACTION]
        shots = record["shots_per_panel"]
        if sum(panel["endpoint_counts"]) != shots:
            raise ValueError("The archived calibration dropped charge outcomes")
        for owner,published,count in zip(sites,panel["forecast"],panel["endpoint_counts"],strict=True):
            p, err = probabilities[owner]
            # The archived spectral probabilities were printed to twelve decimals.
            if abs(p-published) > Q(51,10**14) + err:
                raise ArithmeticError("The dressed propagation misses the archived charge calibration")
            if abs(p-Q(count,shots)) > record["simultaneous_99_halfwidth"] + err:
                raise ArithmeticError("A held seven-owner count exceeds its registered allowance")
        banks.append(probabilities[receiver])
    return banks
