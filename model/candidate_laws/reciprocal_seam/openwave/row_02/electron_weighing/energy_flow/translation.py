"""Reopen the sixth dressed contact and follow its charged stock through every winding."""

from fractions import Fraction
import json
from pathlib import Path

import sympy as sp

from .....electric import swap_term


WORDS = Path(__file__).parent.parent / "free_scale/words.json"


def winding_potentials(words):
    """Return exact (constant, linear, quadratic) electric coefficients for each address."""
    sites, path = words["sites"], words["path"]
    edges = [tuple(edge) for edge in words["edges"]]
    balanced = words["balanced"]["words"]
    wound = words["wound"]["words"]
    assert len(balanced) == len(wound) == len(set(path)) == len(path) == 6
    fields = [tuple(map(Fraction, word["field"])) for word in balanced]
    increments = [0] * len(edges)
    circuit = list(zip(path, path[1:] + path[:1]))
    for a, b in circuit:
        edge = tuple(sorted((a, b)))
        # A lower moving a -> b writes +3 on the outgoing seam at a at every prior flux.
        increments[edges.index(edge)] = 3 if a < b else -3
    recorded_turn = [tuple(s["owners"]) for s in words["wound"]["turns"]]
    assert len(recorded_turn) == len(circuit) and set(recorded_turn) == set(circuit)
    assert sum(value != 0 for value in increments) == 6
    coefficients = []
    for j, (a, b) in enumerate(circuit):
        labels = list(balanced[j]["stocks"])
        assert wound[j]["stocks"] == labels
        x, y = sites.index(a), sites.index(b)
        edge = edges.index(tuple(sorted((a, b))))
        orientation = 1 if a < b else -1
        f = fields[j]
        assert len(f) == len(edges)
        assert all(Fraction(g) - base == shift
                   for g, base, shift in zip(wound[j]["field"], f, increments, strict=True))
        assert (labels[x], labels[y]) == (5, 0)
        term = swap_term(labels[x], labels[y], orientation * f[edge])
        assert term.amplitude == 1 and term.collar is None
        assert term.flux - term.prior_flux == 3
        labels[x], labels[y] = term.left, term.right
        next_fields = list(f)
        next_fields[edge] = orientation * term.flux
        next_word = balanced[j + 1] if j + 1 < len(path) else wound[0]
        assert labels == next_word["stocks"]
        assert next_fields == list(map(Fraction, next_word["field"]))
        constant = sum(v*v for v in f) / 36
        linear = sum(v*d for v, d in zip(f, increments, strict=True)) / 18
        quadratic = Fraction(sum(d*d for d in increments), 36)
        coefficients.append((constant, linear, quadratic))
    return coefficients


def finite_controls():
    """Compare the actual balanced open path with a periodic control that erases the flux."""
    size = 6
    ports = sp.eye(size)
    shift = sp.zeros(size)
    opened = sp.zeros(size)
    for j in range(size):
        shift[(j + 1) % size, j] = 1
        if j + 1 < size:
            difference = ports[:, j] - ports[:, j + 1]
            opened += difference * difference.T / 2
    characteristic = opened.charpoly().as_poly()
    assert characteristic.gcd(characteristic.diff()).degree() == 0
    periodic = ports - (shift + shift.T) / 2
    momentum = (shift - shift.T) / (2 * sp.I)
    assert momentum.H == momentum and momentum.conjugate() == -momentum
    assert periodic * momentum == momentum * periodic and momentum != sp.zeros(size)
    assert opened * momentum != momentum * opened
    return opened, periodic, momentum


def return_lines(coefficients):
    """Enclose two angular frequencies visible in the sharp return on the infinite lift."""
    positions = range(-16, 21)

    def potential(n):
        k, j = divmod(n, len(coefficients))
        a, b, c = coefficients[j]
        return a + b*k + c*k*k

    def count_below(z, *, cut):
        # Negative pivots of H-z count eigenvalues below z. Cutting the two bonds
        # subtracts 1/2 from each endpoint's diagonal; compression retains them.
        negatives = 0
        last = None
        for n in positions:
            pivot = potential(n) + 1 - z
            if cut and n in (positions.start, positions.stop - 1):
                pivot -= Fraction(1, 2)
            if last is not None:
                pivot -= Fraction(1, 4) / last
            assert pivot != 0
            negatives += int(pivot < 0)
            last = pivot
        return negatives

    levels = {
        0: (Fraction("0.8221384973"), Fraction("0.8221384974")),
        1: (Fraction("0.9889167115"), Fraction("0.9889167116")),
        9: (Fraction("2.7843979411"), Fraction("2.7843979412")),
        10: (Fraction("2.8032542753"), Fraction("2.8032542754")),
    }
    # All omitted words have |k| >= 3. Complete the square in
    # V - 3 k²/4 - 1/72 and use positivity of the exterior graph Laplacian.
    for a, b, c in coefficients:
        excess = c - Fraction(3, 4)
        assert excess > 0 and a - Fraction(1, 72) - b*b / (4*excess) >= 0
    exterior_lower = Fraction(3*9, 4) + Fraction(1, 72)
    centre_diagonal = potential(2) + 1
    for i, (low, high) in levels.items():
        assert high < exterior_lower
        assert count_below(low, cut=True) == i
        assert count_below(high, cut=False) == i + 1
        # An even mode with a node at site 1 would have this exact eigenvalue.
        # An odd mode vanishes at site 2, so it cannot also vanish at site 1.
        assert not low <= centre_diagonal <= high
    return {(i, j): (levels[j][0] - levels[i][1], levels[j][1] - levels[i][0])
            for i, j in ((0, 1), (9, 10))}


if __name__ == "__main__":
    coefficients = winding_potentials(json.loads(WORDS.read_bytes()))
    for residue, triple in enumerate(coefficients):
        print(residue, *(str(x) for x in triple))
    finite_controls()
    for (i, j), bounds in return_lines(coefficients).items():
        print(f"E{j} - E{i} angular frequency bounds", *(str(x) for x in bounds))
