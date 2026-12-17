"""A neutral spacer, one fixed release and an independent delayed price."""

import json

import numpy as np

from ..row_14 import uniform as u
from .colour_guard import WORDS

# Left quartet translated on N, right on P. 1 means a positive colour rank.
# Compare two placements on each arm. Choices made in analysis.
OPENINGS = {4: ("115145111", "511145111"), 5: ("411145111", "141145111")}
# Multipliers on the observed channel fraction, then two compression floors.
TESTS = {4: (71, 7.0488, 0.01436), 5: (59, 7.6589, 0.02238)}


def channel(w):
    return (w[:, 4] == 4) & ((w[:, :4] == 1).sum(1) == 3)


def compress(frame, score, floor):
    matrix = (frame * score) @ frame.conj().T
    shifted = matrix - floor * np.eye(len(matrix))
    root = np.linalg.cholesky(shifted)
    assert np.linalg.norm(shifted - root @ root.conj().T) < 1e-10
    return np.linalg.eigvalsh(matrix)[0]


def translations(g, keep, companion, v, score):
    words = g.data[0][keep, :9]
    electric = g.data[3][keep, :9]
    lookup = {"".join(map(str, w)): i for i, w in enumerate(words)}
    det = u.split_cost.split(g, companion)
    result = {}
    for opened in OPENINGS[companion]:
        left, right = opened[:4], opened[5:]
        closed = "4" + left + right if companion == 4 else left + right + "4"
        i, j = lookup[opened], lookup[closed]
        assert channel(words)[i] and not channel(words)[j]
        assert np.array_equal(np.sort(electric[i]), np.sort(electric[j]))
        x = det[:, [i, j]].toarray()
        odd = np.array(
            [(x * ((g.eye - g.gates[k][0]) @ x)).sum(0) / 2 for k in range(8)]
        )
        np.testing.assert_allclose(odd[[6, 2], 0], odd[[6, 2], 1], atol=1e-12, rtol=0)
        assert abs(odd.sum(0) @ [1, -1]) < 1e-12
        # Gated comparisons count every launch; no gap-dependent selection.
        freq = abs(x[np.repeat(keep, 5)].conj().T @ v) ** 2
        result[opened] = {
            "closed": closed,
            "cut_square_sum": int(electric[i] @ electric[i]),
            "odd_A": u.record(odd[[6, 2], 0]),
            "odd_sum": u.record(odd[:, 0].sum()),
            "open_close": u.record(freq @ score),
        }
    return result


def trial(g, companion):
    keep = g.data[0][:, 9] == companion
    ids = np.repeat(keep, 5)
    qualifies = channel(g.data[0][keep])
    assert qualifies.sum() == (16 if companion == 4 else 32)
    det = u.split_cost.split(g, companion)[ids][:, qualifies]
    steps = [
        (g.layer(k)[ids][:, ids], g.generator(k)[ids][:, ids])
        for k in u.split_cost.LAYERS
    ]
    a, b, c, d = [gate for gate, _ in steps]
    v = u.bounds(d @ c @ b @ a)
    price = np.zeros(len(v))
    cuts = []
    rates = []
    x = v
    for gate, h in steps:
        cuts.append(det.conj().T @ x)
        rates.append((abs(x.reshape(252, 5, -1)[qualifies]) ** 2).sum((0, 1)))
        price += (x.conj() * (h @ x)).sum(0).real
        x = gate @ x
    split = np.array([(abs(y) ** 2).sum(0) for y in cuts])
    slope, dp, bp = TESTS[companion]
    # Four possible dates of full separation and four independent test offsets.
    dmin = min(compress(y, price, dp) for y in cuts)
    bmin = min(compress(y, s, bp) for y in cuts for s in split)
    star = price.argmin()
    table = np.column_stack([price, rates[0], split[0]])
    return {
        "layouts": int(qualifies.sum()),
        "lowest_line": u.record(table[star]),
        "dual_intercept": u.record((price - slope * split).min()),
        "full_gap_floor": u.record(np.array([dmin, bmin])),
        "max_score": u.record(split.max()),
        "moves": translations(g, keep, companion, v, table),
    }


def report():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, u.split_cost.LAYERS))))
    g = u.profile.source.guide(False)
    frame = u.embedding(g)
    yes = (np.diff(np.sort(WORDS[:, :3]), axis=1) > 0).all(1)
    np.testing.assert_allclose(
        4 * frame[yes].T @ frame[yes] - np.eye(5),
        3 * np.outer(g.det, g.det),
        atol=1e-12,
        rtol=0,
    )
    return {
        "manifest": reg["manifest"],
        "homes": reg["holders"],
        "unit": u.UNIT,
        "width": u.WIDTH,
        "draws": u.DRAWS,
        "columns": ["price", "layout", "channel"],
        "N": trial(g, 4),
        "P": trial(g, 5),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
