"""Check which surface matchings fit the finite paired aperture."""

import json
from math import lcm

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from .... import survey
from .. import reader


def column(pairs, reports):
    a, left = np.unique(pairs[:, 0], return_inverse=True)
    b, right = np.unique(pairs[:, 1], return_inverse=True)
    rows, cols = len(a), len(b)
    number = np.full((rows, cols), -1)
    number[left, right] = reports
    valid = number >= 0
    if valid.sum() != len(reports):
        raise ValueError("Check duplicate or missing reports")
    single = maximum_bipartite_matching(csr_matrix(valid), perm_type="column")
    if (single >= 0).sum() != min(rows, cols):
        raise ValueError("Smaller side is not saturated")

    # Count copies representing equal probability on each list.
    slots = lcm(rows, cols)
    i = np.repeat(np.arange(rows), slots//rows)
    j = np.repeat(np.arange(cols), slots//cols)
    table = valid[i[:, None], j]
    image = maximum_bipartite_matching(csr_matrix(table), perm_type="column")
    missing, = np.nonzero(image < 0)
    unused = np.setdiff1d(np.arange(slots), image)
    if len(missing) != len(unused):
        raise ValueError("Unbalanced assignment")
    image[missing] = unused
    if not np.all(np.sort(image) == np.arange(slots)):
        raise ValueError("Missing or repeated slot")

    # Two allowed schedules. One keeps the left list exactly uniform,
    # the other the right. Every scheduled pair has a report.
    ia, jb = i.copy(), j[image].copy()
    for k in missing:
        ia[k] = np.flatnonzero(valid[:, jb[k]])[0]
        jb[k] = np.flatnonzero(valid[i[k]])[0]
    schedules = np.stack((number[i, jb], number[ia, j[image]]))
    if schedules.min() < 0:
        raise ValueError("Used a pair outside the observer registration")
    counts = np.bincount(schedules.ravel(), minlength=int(max(reports))+1)
    weight = counts[reports]
    errors = [int(abs(np.bincount(side, weights=weight)-2*slots//size).sum()/2)
              for side, size in ((left, rows), (right, cols))]
    if errors != [len(missing)]*2:
        raise ValueError("The two schedules did not attain the expected cost")
    return dict(left=rows, right=cols, reports=len(reports),
                matched=int(sum(single >= 0)), slots=slots, deficit=len(missing),
                errors=errors, payments=np.column_stack((reports, weight))[weight > 0])


def recover(data, optical):
    x = reader.addresses(data, optical)
    pairs = data.labels[data.terminals]
    if np.intersect1d(*pairs.T).size:
        raise ValueError("The surface lists overlap")
    result = {}
    for value in np.unique(x[:, 0]):
        use = x[:, 0] == value
        result[int(value)] = column(pairs[use], data.reports[use])
    return result


def run():
    data = survey.recover()
    homes = {home: recover(data, i == 0) for i, home in enumerate(data.homes)}
    return dict(manifest=survey.screen_inputs.MANIFEST,
                extract=survey.screen_inputs.EXTRACT, contacts=survey.screen_patch.PIN,
                homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
