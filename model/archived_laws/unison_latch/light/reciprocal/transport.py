"""Use a short field prefix for the opening and withhold subsequent load histories."""

from pathlib import Path
import json
import numpy as np

from ....chime import ports
from ....unison_loom import reader
from ....unison_reply import front, packet
from ..refinement import read
from . import current, fresh, load_bounds

OUT = Path(__file__).with_suffix(".json")


def identify(mesh, lo, hi, close, lab):
    """Stop at first equality of the two bounds, never using a later close."""
    fixed = []
    for n in range(1, len(lo) + 1):
        gain, _ = current.recover(mesh, lo[:n], hi[:n], close[:n])
        signs = np.sign(lo[:n] - hi[:n])
        lower, upper = load_bounds.solve(mesh, lab[:n], signs, gain)
        fixed.append(int(np.sum(lower == upper)))
        if np.array_equal(lower, upper):
            return fixed, lower
    return fixed, None


def continuation(mesh, ballots, initial, lo, hi, prior_signs):
    """Only offers and previous hand outcomes arrive during the calculation."""
    pair = mesh.pair
    a, b = pair.T
    keys = np.asarray(ballots)[pair]
    base = np.lexsort((-keys.min(axis=1), -keys.max(axis=1)))
    loads = initial.copy()
    avg, d = (lo + hi) / 2, (lo - hi) / 2
    angle = d[0] * np.sqrt((1 + 1 / (avg[0] ** 2 + d[0] ** 2)) / 3)
    link = reader.pulses(ports.H[mesh.port], angle)
    e = np.zeros_like(link)
    close = None
    for w, (mean, diff) in enumerate(zip(avg, d, strict=True)):
        if loads.min() != 0 or loads.max() != 2:
            raise ValueError("unexpected continuation")
        order = base
        if close is not None:
            y = prior_signs[w - 1]
            delta = loads[a] - loads[b]
            scores = delta * close - abs(delta) * (1 + y[a] + y[b]) / 2
            order = base[np.argsort(-scores[base], kind="stable")]
        traces, gradient = reader.loops_and_gradient(mesh, link)
        gains = np.empty(len(pair), int)
        lab = np.empty((mesh.n, 3), int)
        words = np.empty_like(lab)
        cursors = np.zeros(mesh.n, int)
        for edge in order:
            i, j = pair[edge]
            left, right = loads[i], loads[j]
            total = left + right
            first = (total + int(diff[edge] > 0)) // 2
            second = total - first
            gains[edge] = first - left
            lab[i, cursors[i]], lab[j, cursors[j]] = j, i
            words[i, cursors[i]] = 27 * left + 9 * right + 3 * first + second
            words[j, cursors[j]] = 27 * right + 9 * left + 3 * second + first
            cursors[i] += 1
            cursors[j] += 1
            loads[i], loads[j] = first, second
        m = current.central(e)
        x = mean - m
        energy = 1 + 2 * abs(m) - 2 * m * gains - gains**2
        e = e + gains[:, None, None] * reader.Y - gradient / 3
        close = current.central(e) + x * np.sqrt(1 + energy / (x**2 + diff**2))
        link = link @ reader.drift(e)
        yield lab, words, close, traces, loads.copy()


def ledger(mesh, initial, visits, gains):
    """Balance retained strict receipts and travelling discrepancies at each home."""
    index = {tuple(row): e for e, row in enumerate(mesh.pair)}
    state = initial.copy()
    paired = np.zeros_like(initial)
    stock = abs(initial - 1)
    net = np.zeros_like(initial)
    summary = []
    for lab, g in zip(visits, gains, strict=True):
        events = 0
        empty_move = 0
        double_move = 0
        quiet_extreme = 0
        for i, j in front._contacts(lab):
            f = g[index[i, j]]
            a, b = state[i], state[j]
            total = a + b
            flux = (total - 2) * f
            both = int(abs(a - b) == 2)
            if f and total == 1:
                empty_move += 1
            if f and total == 3:
                double_move += 1
            if total in (0, 4):
                quiet_extreme += 1
            state[i] += f
            state[j] -= f
            net[i] += flux
            net[j] -= flux
            paired[i] += both
            paired[j] += both
            events += both
            for home in (i, j):
                if abs(state[home] - 1) + paired[home] != stock[home] + net[home]:
                    raise ValueError("local conservation failed")
        summary.append(
            dict(
                strict=events,
                vacancy_moves=empty_move,
                double_moves=double_move,
                quiet_extremes=quiet_extreme,
                live=int(abs(state - 1).sum()),
                recorded=int(paired.sum()),
                at_8=[int(x[8]) for x in (state, paired, net)],
            )
        )
    return summary


def case(info, t, h):
    mesh = current.layout(info)
    lo, hi = t["lo"], t["hi"]
    fixed, initial = identify(mesh, lo, hi, t["close"], t["lab"])
    if initial is None:
        return dict(fixed=fixed, complete=False)
    n = len(fixed)
    visits, words, closes, traces, loads = map(
        np.stack,
        zip(*continuation(mesh, info["ballots"], initial, lo, hi, h[:-1]), strict=True),
    )
    # Reveal targets only for scoring.
    actual = read.words(info)
    np.testing.assert_array_equal(initial, actual[0, :, 0] // 27)
    np.testing.assert_array_equal(visits, t["lab"])
    np.testing.assert_array_equal(words, actual)
    np.testing.assert_array_equal(loads[-1], info["final_loads"])
    if loads[-1].min() == 0 and loads[-1].max() == 2:
        raise ValueError("no stop")
    error = np.abs(closes - t["close"])
    if error.max() > current.TOL:
        raise ValueError("close")
    gains = front._gains(mesh, words, visits)
    rows = ledger(mesh, initial, visits, gains)
    residual = (traces[n:] - t["rate"][n:]) / np.sqrt(3)
    local = residual[:, 12]
    return dict(
        fixed=fixed,
        complete=True,
        opening_discrepancies=int(abs(initial - 1).sum()),
        opening_at_8=int(initial[8]),
        later_writes=len(words) - n,
        later_contacts=(len(words) - n) * len(mesh.pair),
        largest_close_error=float(error.max()),
        later_loop_n=int(residual.size),
        later_loop_sq=float(np.sum(residual**2)),
        later_12_n=int(local.size),
        later_12_sq=float(np.sum(local**2)),
        later_12_inside=int((abs(local) <= 1.95996398454).sum()),
        ledger=rows,
    )


def report():
    return dict(
        receipt=packet.digest(fresh.paths("fresh")[0]),
        cases={str(key[0]): case(i, t, h) for key, (i, t, h) in fresh.load()},
    )


if __name__ == "__main__":
    data = report()
    for key, row in data["cases"].items():
        print(key, {k: v for k, v in row.items() if k != "ledger"})
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
