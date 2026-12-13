"""Challenge all minimum-price determinant gaps, including neutral uppers."""

import numpy as np

from . import veto as v
from . import floor_space as floor

RATE = 0.0001


def extend(chart, progress=None):
    data, spaces, ids = v.e.m.sector(12)
    w, _, _, cuts = data
    _, cost, _, _ = v.e.setup(data, spaces, ids)
    swaps, d = v.e.projection()
    tags = ids[spaces[:, 8] - spaces[:, 0] <= 9].transpose(1, 0, 2, 3).reshape(2, -1)
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [v.e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * cost / 108)[:, None, None]
    single = np.zeros((len(w), 24))
    groups = list(floor.orbits(w, floor.split_rows(w, cuts, 1)))
    assert len(groups) == 24
    for col, group in enumerate(groups):
        single[list(group), col] = 1 / np.sqrt(len(group))
    twins = np.flatnonzero(
        (cost == 12)
        & (w[:, 5] == 4)
        & (w[:, 6] == 4)
        & (w[:, 0] == 0)
        & (w[:, -1] == 0)
    )
    assert len(twins) == 4
    additional = np.zeros((len(w), 4))
    additional[twins, np.arange(4)] = 1
    initial = np.column_stack((floor.extra(w, cuts), single, additional))
    np.testing.assert_allclose(initial.T @ initial, np.eye(48), atol=1e-14)
    all_stops = {}
    for origin in (0, 1, 2):
        x = (initial[:, None, :] * d[None, :, None]).astype(complex)
        stops = {}
        for count in range(origin, 65):
            if count > origin:
                x *= phase
                for k in chart["layers"][(count - 1) % 4]:
                    gates[k](x)
            if count % 4 == 0:
                stops[count - origin] = x[tags, 0, :]
            if count == 48:
                x = x[:, :, :20].copy()
        flat = x.reshape(-1, 20)
        np.testing.assert_allclose(flat.conj().T @ flat, np.eye(20), atol=5e-12, rtol=0)
        all_stops[origin] = stops
        if progress:
            progress(origin, stops)
    return all_stops


def calibration(blocks, more, side, width, end):
    b, f, _, high, _ = v.columns(blocks, side, end)
    alternatives = np.column_stack(
        [
            w[side, :, : width - 16]
            for j in range(3)
            for t, w in more[j].items()
            if t <= end
        ]
    )
    bank = np.column_stack([b, alternatives])
    assert bank.shape == (2430, (1 + 3 * (end // 4)) * width)
    return bank, f[:, : 6 * (end // 4)], high[:, : 16 * (end // 4)]


def fit(blocks, more, side, width, end):
    bank, f, high = calibration(blocks, more, side, width, end)
    right = np.arange(f.shape[1]) // 3 % 2 == side
    a = np.column_stack([bank, f[:, ~right]])
    u, s, _ = np.linalg.svd(a, full_matrices=False)
    rank = int(np.count_nonzero(s > v.CUT))
    q = u[:, :rank]
    residual = v.remove(q, f[:, right])
    gram = residual.conj().T @ residual
    lower = np.linalg.eigvalsh(gram)[0]
    assert lower > RATE
    left = np.linalg.solve(gram, residual.conj().T)
    decoder = np.sqrt(RATE) * v.remove(q, left.conj().T).conj().T
    norm = float(np.linalg.norm(decoder, 2))
    assert norm < 1
    return dict(
        split_columns=bank.shape[1],
        rank=rank,
        kept=float(s[rank - 1]),
        discarded=float(s[rank]) if rank < len(s) else 0.0,
        minimum=float(lower),
        norm=norm,
        higher_split=float(np.linalg.norm(decoder @ high[:, -16]) ** 2),
        split_sum=float(np.linalg.norm(decoder @ bank) ** 2),
        wrong_sum=float(np.linalg.norm(decoder @ f[:, ~right]) ** 2),
        matching_error=float(
            np.linalg.norm(decoder @ f[:, right] - np.sqrt(RATE) * np.eye(sum(right)))
            ** 2
        ),
    )


def read_blocks(chart, blocks, more):
    return dict(
        **chart,
        cut=v.CUT,
        rate=RATE,
        trials=[
            dict(
                width=width,
                end=end,
                sides=[fit(blocks, more, k, width, end) for k in (0, 1)],
            )
            for width, end in [(36, 64), (60, 48), (64, 48)]
        ],
    )


def read(mounted=False):
    chart, blocks = v.signals(mounted)
    return read_blocks(chart, blocks, extend(chart))


if __name__ == "__main__":
    v.e.cli(read, __file__)
