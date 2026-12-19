"""Independent endpoint timing using the other public transfer word and spectral turns."""

import json
import numpy as np

from ...chime import sphere, ports
from ...unison_loom import reader, moment_map
from ..wall_balance import power
from . import timing


def independent(info, tape, stages, speed, windows, *, closing_frame=False):
    grid = reader.layout(info)
    left, right = grid.pair.T
    n = moment_map.bearings(info)
    arcs = 2 * np.arcsin(np.linalg.norm(n[left] - n[right], axis=1) / 2)
    # Spectral free evolution, independently of the axial formula.
    matrix = (ports.H[1] + ports.H[ports.OPPOSITE[1]])[:3, :3]
    values, vectors = np.linalg.eigh(matrix)
    T = np.eye(5, dtype=complex)
    T[:3, :3] = vectors
    periods = np.tile(timing.ANGLES, (1 + 2 * len(windows), 1))
    freq = np.c_[periods[:, 0, None] * values, periods[:, 1], periods[:, 1]].T
    span = np.repeat(np.r_[0.0, np.repeat(windows, 2)], 2)
    scale = np.repeat(np.r_[0.0, np.tile([1.0, 0.0], len(windows))], 2)
    step = span / len(stages)
    dt = step[None, :]
    flight = np.sqrt(
        (dt - arcs[:, None] / speed * scale) * (dt + arcs[:, None] / speed * scale)
    )

    def evolve(z, time):
        return T @ (np.exp(-1j * time[:, None, :] * freq) * (T.conj().T @ z))

    def act(gate, z, time):
        if not closing_frame:
            return gate @ z
        # Apply the physical pulse in the lab at its own fractional time.
        before = evolve(z, (1 - time)[None, :])
        return evolve(gate @ before, (time - 1)[None, :])

    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    hand = np.tile(reader.RESET[None, :, None], (grid.n, 1, len(span)))
    response = []
    for t in range(min(info["passes"], timing.WIDTH)):
        a = words[left, t, grid.slot[:, 0]]
        gain = a // 3 % 3 - a // 27
        transfer = (gain != 0) & (np.abs(a // 27 - a // 9 % 3) == 1)
        pulses = reader.pulses(
            ports.H[grid.port], np.sqrt(reader.S) * (tape["lo"][t] - tape["hi"][t]) / 2
        )
        if t == 0:
            L = pulses.copy()
            field = np.zeros_like(L)
        # Accumulate all rest time since the previous contact, one endpoint
        # at a time. Do not split those turns at unrelated appointments.
        last = np.zeros((grid.n, len(span)))
        for j, edges in enumerate(stages):
            sites = grid.pair[edges].ravel()
            start = 1 - (len(stages) - j) * step
            hand[sites] = evolve(hand[sites], start - last[sites])
            last[sites] = start
            hand[left[edges]] = act(pulses[edges], hand[left[edges]], start)
            hand[right[edges]] = act(
                reader.adjoint(pulses[edges]), hand[right[edges]], start
            )
            moved = edges[transfer[edges]]
            i, k = left[moved], right[moved]
            x = evolve(hand[i], flight[moved])
            y = evolve(hand[k], flight[moved])
            hand[i] = act(reader.adjoint(L[moved]), y, start + step)
            hand[k] = act(L[moved], x, start + step)
            last[i] = last[k] = start + step
        hand = evolve(hand, 1 - last)
        ask = (words[:, t] // 27 != words[:, t] // 3 % 3).any(axis=1)
        view = np.tile(reader.RESET, (grid.n, 1))
        view[1::2, 3] *= 1j
        response.append(abs(np.einsum("ij,ijk->ik", view[ask].conj(), hand[ask])) ** 2)
        hand[ask] = reader.RESET[:, None]
        _, grad = reader.loops_and_gradient(grid, L)
        field += gain[:, None, None] * reader.Y - reader.H * grad
        L = L @ reader.drift(field)
    return np.concatenate(response).reshape(-1, 1 + 2 * len(windows), 2)


def run():
    summary = json.loads((timing.HERE / "timing.json").read_bytes())
    speed = summary["speed"]
    errors = {}
    for key, info, tape, *_ in power.receipts("fresh"):
        grid = reader.layout(info)
        errors[key] = {}
        for mode, stages in timing.layers(info, grid).items():
            a, b = grid.pair.T
            n = moment_map.bearings(info)
            longest = np.max(np.arccos(np.sum(n[a] * n[b], axis=1)))
            windows = (1.0, 0.5, len(stages) * longest / (speed * 0.95))
            expected = independent(info, tape, stages, speed, windows)
            c = tape["lo"] - tape["hi"]
            actual, _ = timing.paths(
                info, c[: timing.WIDTH], grid, stages, speed, windows
            )
            np.testing.assert_allclose(actual, expected, rtol=0.0, atol=1.0e-6)
            errors[key][mode] = float(np.max(abs(actual - expected)))
        derived = independent(
            info, tape, grid.visits, speed, (1.0,), closing_frame=True
        )
        actual, _ = timing.paths(
            info,
            c[: timing.WIDTH],
            grid,
            grid.visits,
            speed,
            (1.0,),
            closing_frame=True,
        )
        np.testing.assert_allclose(derived, actual, rtol=0.0, atol=1e-6)
        errors[key]["closing"] = float(np.max(abs(actual - derived)))
        print(key, errors[key], flush=True)
    return dict(pins=summary["pins"], max_errors=errors)


if __name__ == "__main__":
    (timing.HERE / "check.json").write_text(
        json.dumps(run(), indent=2, allow_nan=False) + "\n"
    )
