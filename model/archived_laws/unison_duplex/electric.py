"""Independent noisy ledger check and the cost of a complete local release."""

import numpy as np
from ..chime import sphere, memory
from ..unison_loom.connection import S
from ..unison_opposed.wave import E, require


def meter(info, tape, near, where, q, change, start):
    rows, m = q.shape
    home = np.arange(m)
    code = sphere._codes(info).reshape(m, rows, 3).transpose(1, 0, 2).astype(int)
    load = code[where, home, -1] // 3 % 3
    stock = load - np.asarray(info["initial_loads"], int)
    i, k = np.where(home[:, None] < near)
    j = near[i, k]
    require(np.all(where[:, i] == where[:, j]), "meter correspondence")
    close = tape["close"][where[:, i], memory.chart(info)[2][i, k]]
    # The signal is observed in twelfths on the two discrete openings.
    power = np.rint(12 * q) / 12
    require(np.max(abs(power - q)) <= E, "resolved twelfths")
    travel = change.sum(2).cumsum(0)
    radial = power - start**2 - travel
    values = np.stack([travel, radial], axis=-1)
    diff = values[:, i] - values[:, j]
    X = values.reshape(-1, 2)
    D = diff.reshape(-1, 2)
    gram = X.T @ X
    # In a held launch only the radial response can be identified.
    if np.linalg.matrix_rank(gram) != 2:
        if np.any(travel) or not np.any(radial):
            return dict(rank=int(np.linalg.matrix_rank(gram))), load
        X = X[:, 1:]
        D = D[:, 1:]
        gram = X.T @ X
    inv = np.linalg.inv(gram)
    beta = inv @ (D.T @ close.ravel() - X.T @ stock.ravel())
    cov = inv @ (D.T @ D) @ inv.T / S
    return (
        dict(
            rank=len(beta),
            beta=beta.tolist(),
            se=np.sqrt(np.diag(cov)).tolist(),
            cov=cov.tolist(),
        ),
        load,
    )


def single_work(q, period, gain, final, load, start):
    # Compare one full radial release at a fixed home. No other wave is present.
    t, i = np.where(np.vstack([start**2, q]) > 0.5)
    t -= 1
    outcomes = []
    rests = np.flatnonzero(i[1:] == i[:-1])
    savings = []
    # Only use a burst bracketed by two complete stationary cycles.
    # The source of a full move has all the power. It has no returns.
    for left, right in zip(rests[:-1], rests[1:], strict=True):
        begin = t[left + 1] + 1
        end = t[right] + 1
        if begin == end:
            continue
        require(end - begin == right - left - 1, "unbroken burst")
        who = i[left + 1 : right]
        rows = np.arange(begin, end)
        pre = gain[rows, who] * 1.0e-6
        post = final[rows, who]
        saved = 0.5 * np.sum(pre**2 - post**2)
        allowance = E * np.sum(abs(post) + abs(pre) + E) + 1.0e-10
        savings.append(float(saved - allowance))
    for a, b, h, g in zip(t[:-1], t[1:], i[:-1], i[1:], strict=True):
        if h != g:
            continue
        require(b - a == period, "rest cycle")
        pre = gain[[a + 1, b], h] * 1.0e-6
        post = final[[a + 1, b], h]
        work = float(0.5 * np.sum(post**2 - pre**2))
        margin = float(E * np.sum(abs(post) + abs(pre) + E) + 1.0e-10)
        unit = 0.25 if period == 3 else 1.0 / 3.0
        prediction = unit * (load[b, h] - load[a + 1, h])
        require(abs(prediction - work) <= margin, "cycle work")
        outcomes.append((work, margin))
    return dict(
        tested=len(outcomes),
        positive=sum(w > d for w, d in outcomes),
        negative=sum(w < -d for w, d in outcomes),
        bursts=len(savings),
        minimum_burst=min(savings, default=None),
    )
