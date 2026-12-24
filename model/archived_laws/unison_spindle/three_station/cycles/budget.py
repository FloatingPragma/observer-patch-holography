"""Allow separate linear work accounts by sphere and charge sign."""

import numpy as np
from scipy.stats import chi2


def design(mesh, trips):
    slot = {
        (int(h), e): int(k)
        for e, (pair, slots) in enumerate(zip(mesh.pair, mesh.slot, strict=True))
        for h, k in zip(pair, slots, strict=True)
    }
    # Count actual intervening appointments by walking the local slot order.
    rows = []
    for h, (t, e), (u, j), trip in trips:
        home = h
        write, edge = t, e
        count = 0
        for label, next_edge, f in [*trip, (u, j, 0)]:
            count += 3 * (label - write)
            count += slot[home, next_edge] - slot[home, edge]
            write, edge = label, next_edge
            if f:
                a, b = mesh.pair[next_edge]
                home = b if home == a else a
        assert home == h
        q = trip[0][2] * (1 if mesh.pair[trip[0][1], 0] != h else -1)
        n = len(trip)
        rows.append([1, n, count - n, u - t, q])
    A = np.asarray(rows, float)
    return np.column_stack((A[:, :4], A[:, :4] * A[:, 4, None]))


def residual(X, Y):
    beta, _, rank, _ = np.linalg.lstsq(X, Y, rcond=None)
    return Y - X @ beta, len(X) - rank


def estimate(mesh, tape, trips, bins=32):
    X = design(mesh, trips)
    opening = (tape["lo"] + tape["hi"]) / 2
    closing = tape["close"]
    readings = np.empty((len(trips), 4))
    moves = {}
    for i, (_, _, _, trip) in enumerate(trips):
        t, e, f = np.array(trip).T
        t -= 1
        for k, j, s in zip(t, e, f, strict=True):
            if (k, j) in moves:
                raise ValueError("overlapping work")
            moves[k, j] = i, s
        a, b = opening[t, e], closing[t, e]
        left = (a + closing[t - 1, e]) / 2
        right = (b + opening[t + 1, e]) / 2
        readings[i] = [
            f @ (2 * a + f),
            f @ (a + b),
            f @ (2 * left + f),
            f @ (left + right),
        ]
    readings /= 12
    n = X[:, 1]
    separate = []
    for col, divisor in enumerate([12, 24]):
        sigma = np.sqrt(n / divisor)
        r, df = residual(X / sigma[:, None], readings[:, col] / sigma)
        separate.append(float(r @ r))

    # For each pair of consecutive moves on one edge the instruments
    # share a signal. Reverse orientations carry the opposite error.
    B = np.zeros((len(trips), len(trips)))
    for (t, e), (i, f) in moves.items():
        if (t + 1, e) in moves:
            j, g = moves[t + 1, e]
            B[i, j] += f * g
            B[j, i] += f * g
    H = B / (4 * np.sqrt(np.outer(n, n))) - np.eye(len(n)) / 2
    d, V = np.linalg.eigh(H)
    if d.max() > 1e-10 or d.min() <= -1:
        raise ValueError("invalid covariance")
    matrix = np.column_stack((readings[:, 2], readings[:, 3] - readings[:, 2], X))
    rotated = V.T @ (matrix / np.sqrt(n[:, None] / 24))
    lower = []
    for lo in np.arange(bins) / bins:
        white = rotated / np.sqrt(1 + d[:, None] * lo * (2 - lo))
        r, rank_left = residual(white[:, 2:], white[:, :2])
        assert rank_left == df
        a, b = r.T
        where = np.clip(-(a @ b) / (b @ b), lo, lo + 1 / bins) if b @ b else lo
        lower.append(float(np.sum((a + where * b) ** 2)))
    return dict(df=int(df), unpaired=separate, bins=bins, floor=min(lower))


def combine(cases):
    df = sum(x["df"] for x in cases)
    totals = [sum(x["unpaired"][j] for x in cases) for j in range(2)]
    floor = sum(x["floor"] for x in cases)
    return dict(
        df=df,
        unpaired=totals,
        unpaired_tails=chi2.sf(totals, df).tolist(),
        floor=floor,
        upper_tail=float(chi2.sf(floor, df)),
    )
