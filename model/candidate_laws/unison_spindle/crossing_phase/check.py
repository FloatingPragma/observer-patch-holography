"""Check the four-angle settings by walking all local slots in forward order."""

from argparse import ArgumentParser
from pathlib import Path
import numpy as np

from ...spindle_projection import travel
from .. import clock
from . import records


def walk(mesh, info, tape, signs):
    end = np.arange(mesh.n)
    codes = clock.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    delta = tape["lo"][: clock.STOP] - tape["hi"][: clock.STOP]
    drive = np.zeros((len(mesh.pair), 5, 5), complex)
    previous = np.zeros(mesh.n, bool)
    for t, d in enumerate(delta):
        pulse = clock.reader.pulses(
            clock.ports.H[mesh.port], np.sqrt(clock.reader.S) * d / 2
        )
        if t == 0:
            link = pulse.copy()
        local = codes[:, t]
        r = travel.route(mesh, local, pulse, link)
        np.testing.assert_array_equal(r.read, signs[t] != 0)
        active = (
            (r.hops == 1)
            & previous[r.origin]
            & (local[r.origin, 0] // 27 == local[:, -1] // 3 % 3)
        )
        block = [
            (t + 1, i, j) for i, j in zip(r.origin[active], end[active], strict=True)
        ]
        previous = r.read
        word = local[mesh.pair[:, 0], mesh.slot[:, 0]]
        odd = (word // 27 + word // 9 % 3) % 2 == 1
        yield r, pulse, link, odd, block
        if t + 1 < len(delta):
            _, grad = clock.reader.loops_and_gradient(mesh, link)
            drive += r.gain[:, None, None] * clock.reader.Y - clock.reader.H * grad
            link = link @ clock.reader.drift(drive)


def independent(info, tape, signs):
    """Split unit-amplitude paths in the travelling ray, never factor the total map."""
    grid = clock.reader.layout(info)
    projections = np.array([clock.AXIS, np.eye(3) - clock.AXIS])
    outputs = []
    low = np.array([1.0, 0.0, 0.0])
    results = []
    for r, pulse, link, odd, block in walk(grid, info, tape, signs):
        if block:
            results.extend(block)
            _, i, j = np.array(block).T
            n = len(i)
            owners = np.arange(grid.n)
            state = np.zeros((grid.n, 3, 8), complex)
            state[:, :, ::4] = (projections @ low).T
            for ids in grid.visits:
                a, b = grid.pair[ids].T
                turn = pulse[ids, :3, :3]
                state[a] = turn @ state[a]
                state[b] = travel.ADJ(turn) @ state[b]
                crossed = ids[r.gain[ids] != 0]
                # Only odd-load changes exchange a hand.
                crossed = crossed[odd[crossed]]
                if not len(crossed):
                    continue
                x, y = grid.pair[crossed].T
                move = np.r_[x, y]
                target = np.r_[y, x]
                orient = link[crossed, :3, :3]
                u = np.concatenate((orient, travel.ADJ(orient)))
                tmp = np.empty_like(state[move])
                for s in (0, 1):
                    arriving = u @ projections[s] @ state[move, :, ::4]
                    for w in (0, 1):
                        tmp[:, :, 2 * s + w :: 4] = projections[w] @ arriving
                state[target] = tmp
                owners[target] = owners[move]
            np.testing.assert_array_equal(owners[j], i)
            first = (projections[:, 0, :] @ state[j]).swapaxes(1, 2).reshape(n, 16)
            high = r.matrix[j, 3, 3] * np.where(j % 2, -1j, 1.0)
            outputs.append(np.column_stack((first, high)) / 2)
    return np.array(results).reshape(-1, 3), (
        np.vstack(outputs) if outputs else np.zeros((0, 17), complex)
    )


def check(data, orientation, projection):
    index = 0
    differences = []
    for k, (key, info, tape, s, c) in enumerate(
        records.matched(orientation, projection)
    ):
        rows, terms = independent(info, tape, s)
        block = slice(index, index + len(rows))
        index += len(rows)
        np.testing.assert_array_equal(data["booking"][block], np.repeat(key, len(rows)))
        np.testing.assert_array_equal(
            rows, np.column_stack([data[f][block] for f in ("write", "source", "end")])
        )
        codes = clock.sphere._codes(info).reshape(320, -1, 3).astype(int)
        np.testing.assert_array_equal(
            data["mark"][block], codes[rows[:, 1], rows[:, 0] - 1, 0] // 27 - 1
        )
        for (_, a, b), i, j in zip(
            rows, data["departure"][block], data["arrival"][block], strict=True
        ):
            if info["partners"][a][i] != b or info["partners"][b][j] != a:
                raise ValueError("unmatched contact slot")
        for law, signs in zip(records.LAWS, (s, c), strict=True):
            np.testing.assert_array_equal(
                data[law][block], signs[rows[:, 0] - 1, rows[:, 2]] > 0
            )
        differences.append(abs(terms - data["terms"][block]).sum(axis=1))
        if k % 64 == 0:
            print(key, index, flush=True)
    if index != len(data["terms"]):
        raise ValueError("unexpected rows")
    return np.concatenate(differences)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    for name in ("panel", "orientation", "projection", "output"):
        cli.add_argument(name, type=Path)
    opt = cli.parse_args()
    with np.load(opt.panel, allow_pickle=False) as data:
        error = check(dict(data), opt.orientation, opt.projection)
    np.save(opt.output, error)
