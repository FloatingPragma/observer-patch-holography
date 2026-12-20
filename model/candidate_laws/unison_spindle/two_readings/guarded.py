"""Mask every possible route by which a later transfer could carry a selected sign."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...unison_loom import reader
from ..registration import fresh, split
from . import allocation, response, study

RECEIPT = Path(__file__).with_suffix('.json')


def safe_contacts(grid, last, t, e, length):
    """Trace the union of possible load paths in the next list of appointments."""
    touched = np.zeros((length, grid.n), bool)
    touched[t[:, None], grid.pair[last[e]]] = True
    safe = np.ones((length, len(grid.pair)), bool)
    for ids in grid.visits:
        left, right = grid.pair[ids].T
        flag = touched[:, left] | touched[:, right]
        safe[:, ids] = ~flag
        touched[:, left] = flag
        touched[:, right] = flag
    # Keep every comparison at the end of both local orders out of the outcome.
    safe[:, last] = False
    return safe


def measure(info, tape):
    grid = reader.layout(info)
    c = response.circuits(grid).turn.sign().toarray()
    last, odd, signs, _ = allocation.appointments(info, tape, grid)
    sites, direction, _, masks = allocation.pairs(c, last)
    size = abs(c).sum(axis=1)
    opening = (tape['lo']+tape['hi'])/2
    close = tape['close']
    delta = (close[:-1]+opening[1:])/2-close[1:]
    potential = tape['rate'][:, :, ::2]@np.array([.4*np.tan(1/18), .6*np.tan(1/12)])

    def answers(eligible):
        t, e = allocation.select(eligible, masks)
        safe = safe_contacts(grid, last, t, e, len(close))
        loops = (delta*safe[:-1])@c.T
        early = ((opening-close)*safe)@c.T
        count = (safe@abs(c).T)[t[:, None], sites[e]]
        predicted = potential[t[:, None]+1, sites[e]]*(2*count/size[sites[e]])

        def signed(reading):
            return signs[t, e]*(direction[e]*reading[t[:, None], sites[e]]).sum(axis=1)

        return np.column_stack((predicted.sum(axis=1), signed(loops),
                                signed(early), count.sum(axis=1)))

    return answers(odd), answers(1-odd)


def totals(r):
    return dict(total=len(r), usable=int(np.sum(r[:, 3] > 0)), edges=int(r[:, 3].sum()))


def audit(root, generate=None):
    original = json.loads(RECEIPT.read_bytes())
    odd, even = [], []
    for cohort in original['cohorts']:
        directory = root/cohort['folder']
        start = cohort['first']
        keys = [f'L2-{start+1000*i}' for i in range(cohort['count'])]
        if generate:
            fresh.generate(directory, generate, keys)
        for _, info, tape, _, _ in split.deliveries(root=directory, keys=keys,
                                                   manifests=cohort['manifests']):
            chosen, controls = measure(info, tape)
            odd.append(chosen)
            even.append(controls)
    x, y = np.vstack(odd), np.vstack(even)
    result = dict(odd=totals(x), even=totals(y), estimate=allocation.assess(x, 1, .004, True),
                  earlier=allocation.assess(x, 2, .004), control=allocation.assess(y, 1, .001))
    study.compare(result, original['results'])
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--generate', type=Path, help='clean checkout of the standalone Collider')
    args = parser.parse_args()
    measured = audit(args.root, args.generate)
    print(measured['odd'], measured['even'], measured['estimate']['intervals'])
