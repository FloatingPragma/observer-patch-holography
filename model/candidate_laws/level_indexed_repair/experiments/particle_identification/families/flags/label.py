"""Check conserved scalar labels and a conditional coherent test of the measured turn."""

from fractions import Fraction
from geometry import rotations
from spectrum import geometry_and_kernel


def turn_cycles(transition):
    remaining = set(transition)
    cycles = []
    while remaining:
        start = min(remaining)
        cycle = []
        flag = start
        while flag in remaining:
            cycle.append(flag)
            remaining.remove(flag)
            flag = transition[flag]
        assert flag == start
        assert len({v for v, _ in cycle}) == 1
        cycles.append(cycle)
    return cycles


def uniform_projection(cycle, weights):
    """Squared overlap with the uniform ray for this real pure input."""
    norm_squared = sum(w * w for w in weights.values())
    amplitude_sum = sum(weights.get(flag, 0) for flag in cycle)
    return Fraction(amplitude_sum**2, len(cycle) * norm_squared)


def compare(level):
    transition = geometry_and_kernel(level)["++"]
    cycles = turn_cycles(transition)
    assert len(cycles) == 12 and all(len(cycle) == 5 for cycle in cycles)
    v, w = cycles[0][0]
    assert {(g[v], g[w]) for g in rotations()} == set(transition)
    for cycle in cycles:
        for i, first in enumerate(cycle):
            second = cycle[(i + 1) % len(cycle)]
            equal = uniform_projection(cycle, {first: 1, second: 1})
            opposite = uniform_projection(cycle, {first: 1, second: -1})
            incoherent = (
                uniform_projection(cycle, {first: 1})
                + uniform_projection(cycle, {second: 1})
            ) / 2
            assert (equal, opposite, incoherent) == (Fraction(2, 5), 0, Fraction(1, 5))
    print(f"Level {level}: 12 transport cycles, 1 rotation orbit; "
          "conditional projection probabilities 2/5, 0, 1/5.")


if __name__ == "__main__":
    for level in (201, 202):
        compare(level)
