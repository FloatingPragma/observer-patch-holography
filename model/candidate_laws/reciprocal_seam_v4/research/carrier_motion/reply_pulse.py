"""One marked terminal answer selects a fixed, charge-free pulse.

Only the matched firing and the chosen receiver's own subsequent readings
are in the reply. Source position, phase, launch label and orientation
do not enter the detector. Only the observer's own clock counts the times.
"""

import json

import numpy as np
from scipy import sparse

from . import aligned, reply_chart
from .registration import HERE, digest

CENTRES = (1597151118, 1597151106)
# At each centre use a different unmerged face not incident to the other.
SLOTS = (2, 1)
DURATION = 50


def operators(board):
    p = board.data["peers"]
    i, j = np.nonzero((p >= 0) & board.data["active"])
    g = sparse.csr_matrix(
        (np.ones(len(i), np.int64), (i, p[i, j])), shape=(len(p),) * 2
    )
    assert (g != g.T).nnz == 0
    t = sparse.csr_matrix(
        (
            np.ones(3 * len(p), np.int64),
            (np.repeat(np.arange(len(p)), 3), board.faces.ravel()),
        ),
        shape=(len(p), len(board.area)),
    )
    # Raw corner sums for one firing, with no preferred slot or bearing.
    return g, t


def instrument(board):
    i = np.searchsorted(board.names, CENTRES)
    assert np.array_equal(board.names[i], CENTRES)
    apertures = board.faces[i, SLOTS]
    assert min(board.boundary[apertures]) > DURATION
    assert (board.area[apertures] == 1).all()
    assert not set(apertures) & set(board.faces[i[0]]).intersection(board.faces[i[1]])
    return apertures


def probes(board, apertures):
    # For initial E=Cq,B=0 the kth reading is a polynomial of L=A^-1 C^T C
    # applied to q. It is symmetric in the A-weighted inner product.
    # Interchange source and receiver, paying the area of each at its end.
    eye = np.zeros((len(board.area), len(apertures)))
    eye[apertures, np.arange(len(apertures))] = 1 / board.area[apertures]
    prev = np.zeros_like(eye)
    now = -(board.lap @ eye) / (3 * board.area[:, None])
    readings = []
    for k in range(DURATION):
        readings.append(now)
        prev, now = now, 2 * now - prev - (board.lap @ now) / (9 * board.area[:, None])
    return np.stack(readings, axis=2)


def pool(board):
    src, raw = aligned.read()
    assert src["manifest_sha256"] == board.meta["manifest_sha256"]
    ids = np.searchsorted(board.names, raw["names"])
    assert np.array_equal(board.names[ids], raw["names"])
    assert board.data["member"][ids].all()
    assert np.min(board.boundary[board.faces[ids]]) >= 3
    return ids


def support(board):
    rec = json.loads((HERE / "sign_release.json").read_bytes())
    assert board.meta["manifest_sha256"] == rec["manifest_sha256"]
    choices = np.array([row[1:3] for row in rec["trials"]])
    names = np.unique(choices)
    ids = np.searchsorted(board.names, names)
    assert np.array_equal(board.names[ids], names)
    return ids


def dictionary(board, ids, order):
    g, t = operators(board)
    for k in range(order):
        t = g @ t
    return t[ids]


def lookup(board, ids, order):
    corner = dictionary(board, ids, order)
    wave = probes(board, instrument(board))
    return np.moveaxis(
        np.array([corner @ wave[:, k] / 3 ** (order + 1) for k in (0, 1)]), 0, 1
    )


# Work at 10^-39 in units of the prepared pulse. Round only the reported
# comparisons to the detector grid of 10^-7. All recurrence products use
# unbounded Python integers. No surface covariance is supplied to the reader.
UNIT = 10**39
GRID = 10**7
RELAYS = 3
NAMES = (
    1597173313,
    1597173634,
    1597173646,
    1597173647,
    1597173645,
    1597173642,
    1597173689,
)


def fixed(matrix):
    # Exact multiplication by an integer sparse matrix, including empty rows.
    m = matrix.copy().tocsr()
    m.eliminate_zeros()
    coeff = m.data.astype(int)
    assert np.array_equal(m.data, coeff)
    active = np.flatnonzero(np.diff(m.indptr))
    start = m.indptr[active]
    a = coeff.astype(object)[:, None]

    def multiply(x):
        result = np.zeros((m.shape[0], x.shape[1]), object)
        result[active] = np.add.reduceat(a * x[m.indices], start, axis=0)
        return result

    return multiply


def integer_waves(board):
    receiver = instrument(board)
    L = fixed(board.lap)
    corners = np.rint(board.area * 6).astype(int)
    assert np.all(corners == board.area * 6) and (corners > 0).all()
    assert (board.lap.diagonal() <= corners).all()
    c = corners.astype(object)[:, None]
    seed = np.zeros((len(c), 2), dtype=object)
    seed[receiver, [0, 1]] = UNIT
    old = np.zeros_like(seed)
    w = -(2 * L(seed) // c)
    for _ in range(DURATION):
        yield w
        w, old = 2 * w - old - (2 * L(w) // (3 * c)), w


def digitize(wave, relay, order):
    divisor = UNIT * 3 ** (order + 1)
    return ((relay(wave) * GRID + divisor // 2) // divisor).astype(np.int32)


def certified(board, ids, order=RELAYS):
    rows = dictionary(board, ids, order)
    assert rows.max() > 0 and rows.min() >= 0
    assert rows.sum(axis=1).max() <= 3 ** (order + 1)
    multiply = fixed(rows)
    return np.stack(
        [digitize(z, multiply, order) for z in integer_waves(board)], axis=-1
    )


def cases(board):
    tree = np.searchsorted(board.names, NAMES)
    assert np.array_equal(board.names[tree], NAMES)
    return np.union1d(support(board), tree)


def structure(board, ids, targets):
    def row(mat, i):
        u = mat.getrow(i)
        return tuple(
            sorted((int(j), int(v)) for j, v in zip(u.indices, u.data, strict=True))
        )

    result = []
    leaves = support(board)
    tree = np.searchsorted(board.names, NAMES)
    for order in range(RELAYS + 1):
        mat = dictionary(board, ids, order)
        rows = [row(mat, j) for j in np.searchsorted(ids, targets)]

        def collect(which, rows=rows):
            return len({rows[i] for i in np.searchsorted(targets, which)})

        result.append(
            {
                "relays": order,
                "leaf_classes": collect(leaves),
                "tree_classes": collect(tree),
                "all_classes": len(set(rows)),
            }
        )
    return result


def audit(table, ids, targets, names):
    from scipy.spatial.distance import cdist

    where = np.searchsorted(ids, targets)
    assert np.array_equal(ids[where], targets)
    out = []
    for j in range(2):
        rows = table[:, j]

        def gaps(count, rows=rows):
            distance = cdist(rows[where, :count], rows[:, :count], metric="chebyshev")
            distance[np.arange(len(where)), where] = np.inf
            i, l = np.unravel_index(distance.argmin(), distance.shape)
            return int(distance[i, l]), [int(names[targets[i]]), int(names[ids[l]])]

        # Opposite independent errors of 10 grid steps in a measured tape
        # and its reference could erase a separation of 20 steps.
        gap, pair = gaps(DURATION)
        assert gap > 21
        low, high = 0, DURATION
        while low + 1 < high:
            m = (low + high) // 2
            if gaps(m)[0] > 21:
                high = m
            else:
                low = m
        out.append(
            {
                "receiver": CENTRES[j],
                "slot": SLOTS[j],
                "gap_units": gap,
                "closest": pair,
                "first_above_21": high,
                "previous": list(gaps(low)),
            }
        )
    return out


def run():
    board = reply_chart.board()
    ids = pool(board)
    targets = cases(board)
    table = certified(board, ids)
    # Compare the independently rounded recurrence with a double-precision
    # matrix calculation. At a rounding boundary either last digit may win.
    assert np.max(np.abs(table - GRID * lookup(board, ids, RELAYS))) < 0.50001
    return {
        "manifest_sha256": board.meta["manifest_sha256"],
        "chart_sha256": digest(reply_chart.META),
        "candidate_holders": len(ids),
        "apertures": instrument(board).tolist(),
        "boundary_distances": board.boundary[instrument(board)].astype(int).tolist(),
        "target_holders": len(targets),
        "classes": structure(board, ids, targets),
        "unit": str(UNIT),
        "grid": GRID,
        "writes": DURATION,
        "receivers": audit(table, ids, targets, board.names),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
