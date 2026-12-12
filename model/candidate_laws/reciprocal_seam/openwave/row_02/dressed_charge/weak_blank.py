"""Weak singlet test on the compensated all-single arm at observer 10."""

from itertools import combinations
import json

import numpy as np
from scipy.sparse.linalg import eigsh

from . import medium, medium_source as source


def opening(m):
    """Keep the unswitched outcome on the matched upper-background replica."""
    word = tuple(map(int, source.WORDS[m][0]))
    neutral, switched = source.launches(word, tuple(1-x for x in word), vacancies=False)
    if (neutral.flux[10, 11], switched.flux[10, 11]) != (0, -3):
        raise ValueError("Wrong central sectors")
    if any(neutral.labels[i] not in (source.U, source.L) for i in source.A[:m]):
        raise ValueError("Expected one weak single per site")
    return neutral


def complement_test(arm):
    """Check twelve times the change in energy by two integer calculations."""
    words = arm.words
    m = words.shape[1]
    np.testing.assert_array_equal(words[::-1], 1-words)
    # The odd prefixes contain site one k times and every other site less often.
    weights = (m-np.arange(m))//2
    delta = (1-2*words) @ weights
    np.testing.assert_array_equal((arm.cuts[::-1]**2-arm.cuts**2).sum(axis=1), 3*delta)
    if weights[0] != m//2 or max(weights[1:]) >= weights[0]:
        raise ValueError("First site not distinguished by the odd prefixes")
    return delta


def pair_table(arm, states):
    """Probability of the odd output for every endpoint transposition."""
    m = arm.words.shape[1]
    rows = []
    for i, j in combinations(range(m), 2):
        order = np.arange(len(arm.words))
        for edge in (*range(i, j), *range(j-2, i-1, -1)):
            order = arm.swaps[order, edge]
        odd = np.sum(abs(states-states[order])**2, axis=0)/4
        rows.append(dict(owners=[source.A[i], source.A[j]], ground=float(odd[0]),
                         singlet=float(odd[1])))
    return rows


def singlet(words):
    """Product of adjacent dressed antisymmetric pairs, used as a detector control."""
    unlike = np.all(words[:, ::2] != words[:, 1::2], axis=1)
    psi = unlike * (-1.)**words[:, ::2].sum(axis=1)
    return psi/np.linalg.norm(psi)


def panel(m, gain):
    launch = opening(m)
    arm = medium.build(m, 0, gain)
    index = arm.position(tuple(int(launch.labels[i] == source.L) for i in source.A[:m]))
    cuts = [launch.flux[i, j] for i, j in zip(source.A[:m-1], source.A[1:m], strict=True)]
    np.testing.assert_array_equal(arm.cuts[index], cuts)
    delta = complement_test(arm)
    # Absolute row sums in thirty-sixths bound the entire positive spectrum.
    row_sums = (arm.cuts**2).sum(axis=1) + 36*gain*np.abs(np.diff(arm.words, axis=1)).sum(axis=1)
    if max(row_sums) >= 36*18:
        raise ValueError("Check clock aliases on this gain")
    energy, modes = eigsh(arm.matrix, k=1, which="SA", v0=np.ones(len(arm.words)))
    ground = modes[:, 0]*np.sign(modes[index, 0])
    if min(ground) <= 0 or np.linalg.norm(arm.matrix @ ground-energy[0]*ground) > 1e-10:
        raise ArithmeticError("Unresolved ground line")
    control = singlet(arm.words)
    rows = pair_table(arm, np.column_stack((ground, control)))
    observed = sum(row["ground"] for row in rows)/len(rows)
    reference = sum(row["singlet"] for row in rows)/len(rows)
    ceiling = m/(4*(m-1))
    if observed >= ceiling or abs(reference-(m+2)/(4*(m-1))) > 1e-12:
        raise ArithmeticError("Weak-current comparison failed")
    return dict(sites=m, gain=gain, initial_cuts=list(map(int, cuts)), maximum_row_36=int(max(row_sums)),
                unchanged_cost_words=int(np.count_nonzero(delta == 0)),
                ground_energy=float(energy[0]), joint_ground_weight=float(ground[index]**2/2),
                odd=observed, ceiling=ceiling, control=reference, pairs=rows)


if __name__ == "__main__":
    print(json.dumps(dict(manifest=source.fork.MANIFEST_SHA, journal=source.fork.JOURNAL_SHA,
                          panels=[panel(m, gain) for m in (8, 12) for gain in (1., .5)]),
                     allow_nan=False))
