"""Finite SU(3) route experiments with all outgoing probe labels retained.

A face is a cyclic list of signed link numbers. Times are measured electric
phases in units of pi/8. The exact contraction below uses no fitted constants,
lattice samples, Euler characteristic, sine product or prescribed loop area.
"""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import product


def graph(*circuits):
    """Turn cyclic vertex lists into signed link lists."""
    labels = {}
    result = []
    for vertices in circuits:
        face = []
        for a, b in zip(vertices, vertices[1:] + vertices[:1], strict=True):
            if a == b:
                raise ValueError("Degenerate link")
            edge = labels.setdefault(tuple(sorted((a, b))), len(labels) + 1)
            face.append(edge if a < b else -edge)
        result.append(tuple(face))
    return tuple(result)


# The final face carries the detector. The input orders need not align.
STRIP = graph((0, 1, 4, 3), (1, 2, 5, 4), (0, 1, 2, 5, 4, 3))
CUBE = graph(
    (0, 1, 2, 3), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7), (4, 5, 6, 7)
)


def split_edge(faces):
    """Replace the first use of one link by an independent register."""
    fresh = max(abs(i) for face in faces for i in face) + 1
    return ((fresh, *faces[0][1:]), *faces[1:])


def occurrences(faces):
    uses = defaultdict(list)
    for f, face in enumerate(faces):
        if len(face) < 2 or len(set(map(abs, face))) != len(face) or 0 in face:
            raise ValueError("Simple circuits on nonzero link numbers required")
        for j, edge in enumerate(face):
            uses[abs(edge)].append((f, j, 1 if edge > 0 else -1))
    if any(len(seq) > 2 for seq in uses.values()):
        raise ValueError("An edge can occur at most twice")
    return uses


def haar_weight(faces, uses, senses):
    """Contract each trace index with its partner by Haar orthogonality.

    A reversed trace conjugates the entries. Indices in this routine
    stay at their original corners so only the centre sign changes.
    """
    parent = {(f, j): (f, j) for f, face in enumerate(faces) for j in range(len(face))}

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    def join(i, j):
        parent[root(i)] = root(j)

    def indices(use):
        f, j, sign = use
        start, end = (f, j), (f, (j + 1) % len(faces[f]))
        return (start, end) if sign > 0 else (end, start)

    for pair in uses.values():
        if sum(senses[f] * sign for f, _, sign in pair) % 3:
            return Fraction(0)
        left, right = pair
        for i, j in zip(indices(left), indices(right), strict=True):
            join(i, j)
    free = len({root(i) for i in parent})
    # One 1/3 per Haar integral and 1/6 per trace orientation.
    return Fraction(3**free, 3 ** len(uses) * 6 ** len(faces))


def charge_patterns(uses, signs):
    """Keep both even terms of each channel until its centre test.

    I and B rho B* are neutral. For an undriven face only I is possible.
    The detector and a commutator each have centre charge +1 or -1.
    A singly charged edge integrates to zero for either sign.
    """
    choices = [("I", "both", "odd") if s else ("I",) for s in signs]
    for terms in product(*choices, ("odd",)):
        if all(
            sum(terms[f] == "odd" for f, _, _ in pair) != 1 for pair in uses.values()
        ):
            yield terms


def histories(faces, times, signs):
    """Yield electric phase number, power of i, and signed Haar weight."""
    if (
        len(faces) < 2
        or len(times) != len(faces)
        or len(signs) != len(faces) - 1
        or any(s not in (-1, 0, 1) for s in signs)
        or any(type(x) is not int or x < 0 for x in times)
        or tuple(times) != tuple(sorted(times))
    ):
        raise ValueError("Use ordered integer phases and one sign per pulse")
    uses = occurrences(faces)
    for pattern in charge_patterns(uses, signs):
        if set(pattern) != {"odd"}:
            raise ValueError("Use one connected family with a terminal comparison")
        for senses in product((-1, 1), repeat=len(faces)):
            weight = haar_weight(faces, uses, senses)
            if not weight:
                continue
            for sides in product((-1, 1), repeat=len(signs)):
                # After each use, only links outstanding on one side
                # contribute to the next electric phase. The second use
                # closes a trace and erases subsequent phases on that link.
                open_links = {}
                phase = 0
                coefficient = weight
                for f, side in enumerate(sides):
                    for edge in map(abs, faces[f]):
                        if edge in open_links:
                            del open_links[edge]
                        else:
                            open_links[edge] = side
                    phase -= sum(open_links.values()) * (times[f + 1] - times[f])
                    coefficient *= Fraction(signs[f] * side, 2)
                yield phase, len(sides), coefficient


def signed_mean(faces, times, signs):
    """Coefficients of the exact mean in Q[z]/(z^8+1), z = exp(i pi/8)."""
    out = [Fraction(0)] * 8
    for phase, turns, coefficient in histories(faces, times, signs):
        parity, power = divmod(phase + 4 * turns, 8)
        out[power] += coefficient * (-1 if parity % 2 else 1)
    return tuple(out)


def plus(faces, times, signs):
    m = signed_mean(faces, times, signs)
    if any(m[1:]):
        raise ValueError("The result is algebraic. Use signed_mean.")
    return (1 + m[0]) / 2


def report():
    data = {}
    for name, faces, times in (
        ("strip", STRIP, (0, 0, 4)),  # x=pi/2, another maximum
        ("cube", CUBE, (0, 1, 1, 1, 1, 5)),
    ):
        n = len(faces) - 1
        signs = (1,) * n
        settings = {
            "positive": (faces, times, signs),
            "reverse_first": (faces, times, (-1, *signs[1:])),
            "omit_first": (faces, times, (0, *signs[1:])),
            "independent_link": (split_edge(faces), times, signs),
            "immediate": (faces, (0,) * (n + 1), signs),
        }
        if name == "cube":
            settings["simultaneous_pulses"] = (faces, (0, 0, 0, 0, 0, 4), signs)
        data[name] = {
            "routes": faces,
            "phases_in_pi_over_8": times,
            "detector_plus": {k: str(plus(*args)) for k, args in settings.items()},
        }
    return {
        "source": "Exact colour contraction on supplied routes, empty links and calibrated electric advances. No archived shots.",
        **data,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
