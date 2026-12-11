"""A finite comparison with the parked stock using whole free-field steps."""

from collections import defaultdict
from math import pi, sin, sqrt

import numpy as np

from .field import H


def alias_weight(potential, frequencies, links, gain, home, cutoff, order=8, center=3.):
    """Bound high energy spectral weight by a centered moment on the exact input."""
    if cutoff <= center or order < 1:
        raise ValueError("Invalid tail moment.")
    edges = [[] for _ in potential]
    kicks = {}
    for k, (i, j, z) in enumerate(links, 1):
        edges[i].append((j, k))
        edges[j].append((i, -k))
        kicks[k], kicks[-k] = z, -z

    # A key stores a site and a signed word of translations. Entries bound
    # shell norms *before* that translation. Distinct words can interfere.
    states = {(home, ()): np.r_[1., np.zeros(order)]}
    levels = np.arange(order+1)
    for _ in range(order):
        new = defaultdict(lambda: np.zeros(order+1))
        for (i, word), v in states.items():
            z = sum((kicks[j] for j in word), np.zeros_like(frequencies))
            g = frequencies * z
            diagonal = potential[i] + len(edges[i])*gain/2 - center + g @ z
            dest = new[i, word]
            dest += v * np.maximum(abs(min(frequencies)*levels + diagonal),
                                    abs(max(frequencies)*levels + diagonal))
            weight = np.linalg.norm(g) * np.sqrt(levels[1:])
            dest[1:] += v[:-1] * weight
            dest[:-1] += v[1:] * weight
            for j, k in edges[i]:
                extended = list(word)
                if -k in extended:
                    extended.remove(-k)
                else:
                    extended.append(k)
                new[j, tuple(sorted(extended))] += gain/2 * v
        states = new
    amplitudes = np.zeros(len(potential))
    for (i, _), v in states.items():
        amplitudes[i] += np.linalg.norm(v)
    return min(1., (np.linalg.norm(amplitudes) / (cutoff-center)**order)**2)


def filter_readings(report, columns, potential, frequencies, links, gain, home, mask,
                    periods=16384, repeats=4):
    """Bound success and a subsequent position reading for any holding time."""
    lo, hi = report["ground"]
    center = (lo+hi)/2
    delta = report["first"][0] - center
    width = (hi-lo)/2
    angle = periods*H*width/2
    if not (0 < delta*H < pi and 0 <= angle < pi and repeats >= 1):
        raise ValueError("The chosen pulse cannot resolve this line.")
    # Average the relative unitary for n=0..periods-1 and herald the
    # uniform register. At resonance take sinc(0) by continuity.
    signal = (sin(angle)/angle if angle else 1.) ** (2*repeats)
    side = min(1., 1/(periods * sin(H*delta/2))) ** (2*repeats)
    alias = alias_weight(potential, frequencies, links, gain, home,
                         center + 2*pi/H - delta)
    good = report["input_weight"][0] * signal
    if good <= 0 or side + alias >= good:
        raise ValueError("The recorded durations cannot isolate this line.")
    outside = (side+alias)/(good+side+alias)
    error = sqrt(outside) + report["detector_error"]
    at_mask = np.sum(columns[mask]**2)
    return dict(
        durations=periods, repetitions=repeats,
        tune_relative_to_parked=center-potential[home],
        off_line_weight_bound=side, high_frequency_weight_bound=alias,
        herald_probability=[good, min(1., report["input_weight"][1]+side+alias)],
        conditional_excited_weight_bound=outside,
        held_position_probability=[max(0., at_mask-error), min(1., at_mask+error)],
    )
