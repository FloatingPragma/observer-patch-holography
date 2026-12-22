"""An atlas of Euclidean guide neighborhoods from cyclic contact lists."""

from collections import Counter, deque
import numpy as np
from ...unison_tally.meters import OPEN, OTHER, FROM_ZERO, CLOSE, require
from .law import link


def distances(near, h):
    result = np.full(len(near), -1, dtype=int)
    result[h] = 0
    queue = deque([h])
    while queue:
        i = queue.popleft()
        for j in near[i]:
            if result[j] < 0:
                result[j] = result[i] + 1
                queue.append(j)
    require(min(result) == 0, "unreached home")
    return result


def clocks(near, lab, marks):
    # Return paths run along guides. Check even the absent late answers.
    n = len(near)
    zero = distances(near, 0)
    # Each challenge and individual return occurs at most once.
    # CLOSE records successive updates and is not a single receipt.
    for stamps in (lab[:, :, :CLOSE], lab[:, :, 4 : 4 + n]):
        require(np.all(stamps >= 0), "negative stamp")
        require(np.all(np.count_nonzero(stamps, axis=0) <= 1), "duplicate stamp")
    opening = lab[:, :, OPEN].max(axis=0)
    require(np.all(opening > 0), "missing opening")
    unit = lab[:, :, OTHER].max(axis=0) - opening
    require(min(unit) > 0, "unit")
    answer = lab[:, :, 4 : 4 + n].max(axis=0)
    sync = lab[:, :, FROM_ZERO].max(axis=0)
    # A short run can end before the challenge from 0 arrives. Demand
    # exactly the receipts due by each home’s own last observed mark.
    due = opening + unit * zero
    require(np.array_equal(sync, np.where(due <= marks[-1], due, 0)), "zero challenge")
    for h, row in enumerate(near):
        expected = opening[h] + 2 * unit[h] * distances(near, h)
        require(
            np.array_equal(answer[h], np.where(expected <= marks[-1, h], expected, 0)),
            "returns",
        )
        require(all(answer[h, j] == opening[h] + 2 * unit[h] for j in row), "direct")
    return dict(
        homes=n,
        sync=int(np.count_nonzero(sync)),
        zero_returns=int(np.count_nonzero(answer[0])),
        missing=int(np.count_nonzero(answer == 0)),
    )


def circuits(near):
    # A directed edge has one face on its left. Work only with addresses.
    unused = {(i, j) for i, row in enumerate(near) for j in row}
    faces = Counter()
    while unused:
        start = min(unused)
        i, j = start
        frame = np.eye(3, dtype=int)
        shift = np.zeros(3, dtype=int)
        count = 0
        while True:
            require((i, j) in unused, "face")
            unused.remove((i, j))
            k, l = near[i].index(j), near[j].index(i)
            shift += frame[:, k]
            frame = frame @ link(k, l)
            i, j = j, near[j][(l + 1) % 3]
            count += 1
            if (i, j) == start:
                break
        # The developed route turns one quarter of a circle at each home.
        require(count in (5, 6), "valence")
        require(np.trace(frame) == (1 if count == 5 else -1), "rotation")
        require(shift @ shift == count - 4, "displacement")
        faces[count] += 1
    n = len(near)
    require(faces[5] == 12 and 2 * faces[6] == n - 20, "closed sphere")
    return dict(five=faces[5], six=faces[6])
