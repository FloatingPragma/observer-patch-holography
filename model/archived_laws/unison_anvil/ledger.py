"""Audit charge and energy through both ends of each contact from delivered records."""

import numpy as np
from ..unison_tally.meters import require, OPEN, OTHER
from .law import width, COLUMNS

U = 1_000_000


def rows_at(lab, mode):
    unit = int(lab[:, OTHER].max() - lab[:, OPEN].max())
    rows = lab[:, -width(mode) :].astype(np.int64)
    rows = rows[np.argsort(rows[:, 0])]
    require(
        len(rows) >= 3 and rows[0, 0] == 0 and rows[1, 0] == lab[:, OPEN].max(),
        "opening",
    )
    require(unit > 0 and (np.diff(rows[1:, 0]) == unit).all(), "clock")
    return rows


def audit(info, tape, mode, hand):
    near = np.array(info["neighbors"])
    n = len(near)
    data = np.stack([rows_at(tape["lab"][:, i], mode) for i in range(n)], axis=1)
    count = len(data)
    contact = data[:, :, 6:84].reshape(count, n, 3, 26)
    meter = data[:, :, 102:-2].reshape(count, n, 3, COLUMNS[mode])
    marks = data[:, :, 3:6]
    require(not np.any(marks[0]) and not np.any(meter[0]), "quiet opening")
    stock = data[:, :, -2]
    charge = data[:, :, 2] + data[:, :, -1]
    net = (contact[:, :, :, 9] - contact[:, :, :, 3]).sum(axis=2)
    require(
        np.max(np.abs(np.diff(charge, axis=0, prepend=0) - net)) <= 2, "signed charge"
    )
    # Capture and release change the occupation by integers.
    captures = meter[:, :, :, 5].sum(axis=2)
    source = np.zeros_like(marks)
    if mode == "release":
        source = meter[:, :, :, 9]
    require(
        np.array_equal(
            np.diff(stock, axis=0, prepend=0), captures - np.abs(source).sum(axis=2)
        ),
        "stored units",
    )
    require(
        np.array_equal(marks.sum(axis=2), captures + meter[:, :, :, 4].sum(axis=2)),
        "landing",
    )
    # Match the two stamped series in local echo order. They must
    # report identical powers and opposite transfers and voltages.
    i, k = np.nonzero(np.arange(n)[:, None] < near)
    j = near[i, k]
    l = np.array([list(near[b]).index(a) for a, b in zip(i, j)])
    first, other = contact[:, i, k], contact[:, j, l]
    sign = np.ones(26, dtype=np.int64)
    sign[[2, 3, 9, 14, 15]] = -1
    require(np.array_equal(first, other * sign), "endpoint")
    controls = data[:, :, 84:90].reshape(count, n, 3, 2)
    taps = data[:, :, 90:102].reshape(count, n, 3, 4)
    require(np.array_equal(controls[:, i, k], controls[:, j, l]), "brake settings")
    require(np.array_equal(taps[:, i, k], taps[:, j, l]), "clock taps")
    if mode != "isolated":
        require(np.array_equal(meter[:, i, k, 7], meter[:, j, l, 7]), "contact impulse")
        require(np.array_equal(meter[:, i, k, 8], -meter[:, j, l, 8]), "contact work")
    routed = meter[:, :, :, 3] - meter[:, :, :, 1]
    if mode == "release":
        routed = routed + meter[:, :, :, 11]
    # A resting charge at a vertex can change its chosen contact
    # without travelling. Count these choices from the share balance
    # at each end before looking at the energy discrepancy.
    high = contact[:, :, :, 8]
    share = np.where(near > np.arange(n)[:, None], contact[:, :, :, 10] - high, high)
    residual = (
        np.diff(share, axis=0, prepend=0)
        + contact[:, :, :, 2]
        + marks
        - meter[:, :, :, 4]
        - np.abs(source)
        - np.abs(contact[:, :, :, 9])
    )
    rest = ((residual + U // 2) // U) * U
    require(
        np.max(np.abs(residual - rest)) <= 1 and not np.any(rest.sum(axis=2)),
        "vertex transfer",
    )
    require(hand == "loom" or not np.any(rest), "no resting choice for Spindle")
    routed += rest // 2
    paid = np.abs(first[:, :, 9]) + routed[:, i, k] + routed[:, j, l]
    increase = np.diff(first[:, :, 11], axis=0, prepend=0)
    G, H = first[:, :, 14], first[:, :, 15]
    # At most eight rounded powers and two voltage squares. Bound
    # the rounding error in millionths with no cancellation assumed.
    work = (G.astype(float) - H) * (G + H) / (2 * U)
    gap = np.abs(increase - paid - work)
    limit = 0.5001 * (8 + (np.abs(G) + np.abs(H)) / U) + 1e-5
    require((gap <= limit).all(), "contact energy")
    made = np.abs(first[:, :, 9]).sum(axis=1) * 2
    require(
        np.array_equal(stock.sum(axis=1) + first[:, :, 10].sum(axis=1), made.cumsum()),
        "population",
    )
    return dict(
        reassignments=int(np.maximum(rest, 0).sum() // U),
        events=int(marks.sum() // U),
        bound=int(stock[-1].sum() // U),
        mobile=int(first[-1, :, 10].sum() // U),
        converted=int(made.sum() // U),
        captures=int(captures.sum() // U),
        emissions=int(np.abs(source).sum() // U),
        last3=int(marks[-3:].sum() // U),
        homes=int(np.any(marks[-3:], axis=(0, 2)).sum()),
        balances=int(gap.size),
    )
