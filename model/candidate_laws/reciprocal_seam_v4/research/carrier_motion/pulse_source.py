"""Generate held-out terminal replies by the actual first-order face step.

Each entry of a receiver's tape is its own local flux. A count is the
number of ideal repetitions yielding the same grid reading. All field
preparations use exactly the same three neighbour operations.
"""

import itertools
import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import meeting_source, reply_chart
from . import reply_pulse as rp
from .registration import HERE, digest

FILE = HERE / "pulse_source.json"
SEED = 202612151
SAMPLES = 2**18
COPIES = 128
LAUNCH = 4
LAST = 6
# Opposite diagonals of the earlier rectangle. Do not change the four
# visits, gains or receiver settings between the two preparations.
TWINS = ((1597150767, 1597171991), (1597150761, 1597171997))


def forward(board, senders):
    # A marked endpoint fires. On each of three local writes take the sum
    # over open incoming slots divided by THREE, including silences. A
    # return over the previous edge is allowed. Split over three corners.
    receivers = rp.instrument(board)
    data = board.data
    active = data["active"] & (data["peers"] >= 0)
    i, j = np.nonzero(active)
    others = data["peers"][i, j]
    out = np.empty((len(senders), 2, rp.DURATION))
    for left in range(0, len(senders), 12):
        batch = senders[left : left + 12]
        amp = np.zeros((len(board.names), len(batch)))
        amp[batch, np.arange(len(batch))] = 1.0
        for _ in range(rp.RELAYS):
            new = np.zeros_like(amp)
            np.add.at(new, i, amp[others] / 3)
            amp = new
        q = np.zeros((len(board.area), len(batch)))
        for slot in range(3):
            np.add.at(q, board.faces[:, slot], amp / 3)
        q /= board.area[:, None]
        # The responders prepare only a seam difference. B has no
        # initial perturbation. Propagate the signed reports as two
        # actual steps, without the receiver's polynomial recurrence.
        c = board.inc
        e = c @ q
        b = np.zeros_like(q)
        for k in range(rp.DURATION):
            b -= (c.T @ e) / (3 * board.area[:, None])
            e += (c @ b) / 3
            out[left : left + len(batch), :, k] = b[receivers].T
    return out


def registered_tree(board):
    ix = np.searchsorted(board.names, rp.NAMES)
    assert np.array_equal(board.names[ix], rp.NAMES)
    priority = []
    for a, b in itertools.pairwise(ix):
        d = board.data
        slot = int(np.flatnonzero((d["peers"][a] == b) & d["active"][a]).item())
        back = d["back"][a, slot]
        assert board.faces[a, slot] == board.faces[b, back]
        priority.append(int(d["priority"][a, slot]))
    assert len(set(priority)) == 6
    edges = [(rp.NAMES[k], rp.NAMES[k + 1]) for k in np.argsort(priority)]
    sector = Sector(
        edges, {x: 1 + int(i == LAUNCH) for i, x in enumerate(rp.NAMES)}, [0] * 6
    )
    assert np.all(np.asarray(sector.fluxes) == 0)
    return sector, priority


def probabilities(board):
    s, _ = registered_tree(board)
    indices = [
        next(i for i, word in enumerate(s.words) if word[s.owners.index(n)] == 2)
        for n in rp.NAMES
    ]
    state = s.launch()
    watched = abs(state) ** 2
    rows = []
    for n in range(LAST + 1):
        rows.append([abs(state[indices]) ** 2, watched[indices]])
        step = expm(-1j * s._generator(s.layers[n % len(s.layers)]))
        state = step @ state
        watched = abs(step) ** 2 @ watched
    values = np.asarray(rows)
    # Remove only round-off, using the Gaussian-integer denominator.
    den = 2 ** np.arange(LAST + 1)
    numer = np.rint(values * den[:, None, None]).astype(int)
    assert abs(numer / den[:, None, None] - values).max() < 1e-12
    return numer / den[:, None, None]


def arms(board):
    reg = meeting_source.read()
    assert board.meta["manifest_sha256"] == reg["manifest_sha256"]
    partners = {a: b for row in reg["links"] for a, b in (row, row[::-1])}
    teams = reg["teams"][0] + [[-1, *TWINS[0]], [-2, *TWINS[1]]]
    result = []
    for k, i, j in teams:
        left, right = partners[i], partners[j]
        for a, b in ((i, left), (j, right)):
            h, g = np.searchsorted(board.names, [a, b])
            assert {a, b} == set(board.names[[h, g]])
            active = board.data["active"]
            assert min(active[h].sum(), active[g].sum()) == 1
            assert g in board.data["peers"][h, active[h]]
        result.append((k, [i, j], [left, right]))
    return result


def team(rng, openings, prob, pages):
    # Draw compressed repeated counts, shuffling the unknown windows
    # before either reader sees the terminal detector traces.
    def samples(choices, rates, n):
        counts = rng.multinomial(n, rates)
        pairs = [
            [pages[x], int(count)]
            for x, count in zip(choices, counts, strict=True)
            if count
        ]
        rng.shuffle(pairs)
        return pairs

    order = rng.permutation(len(openings))
    recorded = []
    reveal = []
    for j in order:
        tag, a, b = openings[j]
        reveal.append(tag)
        recorded.append(
            [
                samples(choices, np.full(len(choices), 1 / len(choices)), COPIES)
                for choices in (a, a + b, b)
            ]
        )
    return {
        "leaves": recorded,
        "single": [samples(rp.NAMES, p, SAMPLES) for p in prob[:, 0]],
        "monitored_five": samples(rp.NAMES, prob[5, 1], SAMPLES),
        "reveal": reveal,
    }


def run():
    board = reply_chart.board()
    sites = rp.cases(board)
    replies = forward(board, sites)
    measured = np.rint(rp.GRID * replies).astype(int)
    prob = probabilities(board)
    openings = arms(board)
    banks = []
    for bank in range(2):
        rng = np.random.default_rng(SEED + bank)
        order = rng.permutation(len(sites))
        pages = {int(board.names[n]): int(i) for i, n in enumerate(sites[order])}
        record = team(rng, openings, prob, pages)
        record["tapes"] = measured[order, bank].tolist()
        banks.append(record)
    return {
        "release": board.meta["release"],
        "run": board.meta["run"],
        "manifest_sha256": board.meta["manifest_sha256"],
        "chart_sha256": digest(reply_chart.META),
        "leaf_registration": digest(meeting_source.FILE),
        "receivers": rp.CENTRES,
        "grid": rp.GRID,
        "writes": rp.DURATION,
        "single_count": SAMPLES,
        "copies": COPIES,
        "sampling_seed": SEED,
        "banks": banks,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
