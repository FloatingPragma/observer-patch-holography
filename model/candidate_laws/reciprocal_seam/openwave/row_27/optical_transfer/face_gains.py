"""Invert seven bookings for the seventeen face multipliers on this aperture."""

import sympy as sp


# Each stage uses (moment, receiver, launch) from the five named stations.
# Once the preceding faces are known, these channels are affine in the
# listed gains and independent of all remaining gains. The solver checks
# both properties on the actual chart before using the records.
AFFINE_STAGES = (
    ((0, 9, 4, 12, 7), [(1, i, i) for i in range(5)]),
    ((3, 5, 6, 10, 11), [(2, 1, 1), (2, 1, 2), (2, 2, 2), (2, 3, 3), (2, 4, 4)]),
    ((2, 15), [(4, 1, 1), (4, 3, 3)]),
    ((1,), [(4, 0, 1)]),
    ((8,), [(2, 0, 0)]),
)


def recover(gram, heads, inputs, moments):
    """Return a globally unique exact preimage or reject an ambiguous fit."""
    g, h, b = map(sp.Matrix, (gram, heads, inputs))
    faces = sp.symbols(f"w:{g.rows}")
    known = {}

    def equations(channels):
        weighted = sp.diag(*(known.get(w, w) for w in faces)) * g
        out = []
        for k, r, e in channels:
            row = h[r, :]
            # Only propagate paths reached by this receiver with this length.
            for _ in range(k):
                row = (row * weighted).applyfunc(sp.expand)
            out.append(sp.expand((row * b[:, e])[0] - moments[k][r, e]))
        return out

    for indices, channels in AFFINE_STAGES:
        variables = [faces[i] for i in indices]
        eq = equations(channels)
        if any(expr.free_symbols - set(variables) for expr in eq):
            raise ValueError("A booked channel depends on an unidentified adjacent face")
        A, rhs = sp.linear_eq_to_matrix(eq, variables)
        solution = sp.linsolve((A, rhs), variables)
        if len(solution) != 1 or any(x.free_symbols for x in next(iter(solution))):
            raise ValueError("The affine face comparison is ambiguous or inconsistent")
        known.update(zip(variables, next(iter(solution)), strict=True))

    # The remaining three faces can have coupled responses at the central
    # head. The reduced ideal must specify each one separately.
    remaining = [w for w in faces if w not in known]
    eq = equations([(k, 0, 0) for k in range(4, 8)])
    basis = sp.groebner(eq, *remaining, domain=sp.QQ)
    if len(basis) != len(remaining) or any(
        p.as_expr() != w + p.TC() for p, w in zip(basis.polys, remaining, strict=True)
    ):
        raise ValueError("Outer face readings do not establish a unique linear basis")
    known.update((w, -p.TC()) for w, p in zip(remaining, basis.polys, strict=True))
    # Validate every input channel, including those unused by the inverse.
    weights = [known[w] for w in faces]
    weighted = sp.diag(*weights) * g
    predicted = b
    for measured in moments:
        if h * predicted != sp.Matrix(measured):
            raise ValueError("Recovered gains contradict another station reading")
        predicted = weighted * predicted
    return [str(value) for value in weights]
