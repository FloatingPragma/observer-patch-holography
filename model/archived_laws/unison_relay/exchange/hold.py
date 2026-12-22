"""Score the first post-release detector of each stationary Relay hand."""

import json
from math import log, pi, sqrt

import numpy as np

from ...chime import ports
from ...unison_loom import reader
from ...unison_reply import front, packet
from .. import trace
from ..echo import flux_runs

FIRST, FREE = 4, 64  # zero-based indices of writes 5 and 65
LENGTH = FREE - FIRST
WIDTH = LENGTH * (3 + sqrt(5)) / 2
FREQ = (pi / 6) * np.r_[np.arange(LENGTH + 1), WIDTH]
CUT = log(100)
PAD = 1e-8


def coefficients(info, tape):
    """Map (write index, read site) to (hold site, amplitude coefficients).

    No sign values, later appointments or settlement time are used to select a
    read. No sign is scored twice, even if a reset hand later moves again.
    """
    mesh = reader.layout(info)
    words, labels = front._words(info), tape["lab"]
    gains = front._gains(mesh, words, labels)
    changed = words // 27 != words // 3 % 3
    mask = changed.any(2) & (words[:, :, -1] // 3 % 3 == 1)
    if len(labels) <= FREE or np.any(changed[FIRST:FREE]):
        raise ValueError("expected the entire stationary hold and release")

    edges = {tuple(pair): k for k, pair in enumerate(mesh.pair)}
    angles = (tape["lo"] - tape["hi"]) / sqrt(12)
    axis = np.outer(ports.N[1], ports.N[1])
    nominal = trace._clock()
    owner = np.arange(mesh.n)
    # Each column is the coefficient of one frequency. Ordinary writes
    # merely apply their recorded pulse and transport matrices to each.
    v = np.zeros((mesh.n, 5, len(FREQ)), complex)
    v[:, :, 0] = reader.RESET
    out = {}
    for k, lab in enumerate(labels):
        turns = reader.pulses(ports.H[mesh.port], angles[k])
        if k == 0:
            links, electric = turns.copy(), np.zeros_like(turns)
        if FIRST <= k < FREE:
            # Only the transverse triplet gains one power of exp(-i pi s/6).
            part = v[:, :3, : k - FIRST + 1]
            fixed = axis @ part
            moving = part - fixed
            part[:] = fixed
            v[:, :3, 1 : k - FIRST + 2] += moving
            # The doublet phase commutes with every pulse during the hold.
            if k == FREE - 1:
                v[:, 3:, -1] = v[:, 3:, 0]
                v[:, 3:, 0] = 0
        else:
            v = nominal @ v

        for a, b in front._contacts(lab):
            e = edges[a, b]
            x, y = turns[e] @ v[a], reader.adjoint(turns[e]) @ v[b]
            if gains[k, e]:
                x, y = reader.adjoint(links[e]) @ y, links[e] @ x
                if k >= FREE:
                    owner[a], owner[b] = owner[b], owner[a]
            v[a], v[b] = x, y
        for site in np.flatnonzero(mask[k]):
            if k >= FREE and owner[site] >= 0:
                row = (v[site, 0] + (-1j if site % 2 else 1) * v[site, 3]) / sqrt(2)
                out[k, site] = (owner[site], row)
                owner[site] = -1
            v[site] = 0
            v[site, :, 0] = reader.RESET
        if k + 1 < len(labels):
            _, force = reader.loops_and_gradient(mesh, links)
            electric += gains[k, :, None, None] * reader.Y - reader.H * force
            links = links @ reader.drift(electric)
    if len({s for s, _ in out.values()}) != len(out):
        raise ValueError("repeated hold site")
    return out


def collect():
    homes, rows, signs, occasions = [], [], [], []
    error = 0.0
    for key, (info, t, h) in flux_runs.load():
        tape = {k: t[k] for k in ("lo", "hi", "lab")}
        selected = coefficients(info, tape)
        check = trace.probabilities((info, tape, np.zeros_like(h)))
        for (k, site), (home, row) in selected.items():
            if abs(h[k, site]) != 1:
                raise ValueError("missing outcome")
            p = abs(row @ np.exp(-1j * FREQ)) ** 2
            error = max(error, abs(p - check[k, site]))
            homes.append(home)
            rows.append(row)
            signs.append(h[k, site])
            occasions.append([int(key), int(home), k + 1, int(site)])
    if error > 1e-10:
        raise ArithmeticError("nominal replay mismatch")
    return np.array(homes), np.array(rows), np.array(signs), occasions, float(error)


def likelihood(rows, signs, rates):
    """Observed sign probabilities and first derivatives, indexed by rate, read."""
    phase = np.exp(-1j * np.outer(rates, FREQ))
    a = phase @ rows.T
    da = (phase * (-1j * FREQ)) @ rows.T
    plus = abs(a) ** 2
    if not np.isfinite(plus).all() or np.any(plus > 1 + PAD):
        raise ArithmeticError("invalid probability")
    return np.where(signs > 0, plus, 1 - plus), 2 * signs * (da * a.conj()).real


def profile(rows, signs, grid):
    """A lower bound on reference log advantage on each rate interval."""
    centre, h = (grid[1:] + grid[:-1]) / 2, np.diff(grid)[:, None] / 2
    base = likelihood(rows, signs, [1.0])[0][0]
    if np.min(base) <= PAD:
        raise ArithmeticError("unresolved reference probability")
    y, derivative = likelihood(rows, signs, centre)
    # Taylor majorant, then log tangent. Keep the common rate within each cell.
    c = y + FREQ[-1] ** 2 * h**2 / 4 + PAD
    upper = np.log(c).sum(1) + h[:, 0] * abs((derivative / c).sum(1))
    return np.log(base - PAD).sum() - upper


def intervals(grid, floor):
    ok = floor <= CUT
    starts = np.where(ok & ~np.r_[False, ok[:-1]])[0]
    ends = np.where(ok & ~np.r_[ok[1:], False])[0] + 1
    return np.column_stack([grid[starts], grid[ends]]).tolist()


def quotient(grid, a, b):
    """Outer range of s13/s5 for two independently varying rates."""
    lo, hi = np.inf, 0.0
    for k, v in enumerate(a):
        j = np.flatnonzero(b + v <= CUT)
        if len(j):
            lo = min(lo, grid[k] / grid[j[-1] + 1])
            hi = max(hi, grid[k + 1] / grid[j[0]])
    return [float(lo), float(hi)]


def report():
    homes, rows, signs, occasions, error = collect()
    rates = [0, 0.88, 1.12]
    prob, _ = likelihood(rows, signs, [1, *rates])
    if np.min(prob) <= PAD:
        raise ArithmeticError("unresolved point probability")
    grid = np.linspace(0.7, 1.3, 3001)
    check = likelihood(rows, signs, [0.895, 0.7, 1.3])[0]
    contrasts = np.log(prob[0]) - np.log(check)
    floors, summaries = {}, {}
    for key in ("all", "13", "5"):
        mask = np.ones(len(homes), bool) if key == "all" else homes == int(key)
        ll = np.log(prob[:, mask]).sum(1)
        floors[key] = profile(rows[mask], signs[mask], grid)
        summaries[key] = dict(
            reads=int(mask.sum()),
            log_reference=float(ll[0]),
            log_ratios={
                str(s): float(ll[0] - rival)
                for s, rival in zip(rates, ll[1:], strict=True)
                if s or key == "all"
            },
            retained=intervals(grid, floors[key]),
        )
    return dict(
        receipt=packet.digest(flux_runs.BOOK),
        executions=flux_runs.COUNT,
        writes=[FIRST + 1, FREE],
        first_reads=len(homes),
        unread=20 * flux_runs.COUNT - len(homes),
        by_hold_site=np.bincount(homes, minlength=20).tolist(),
        replay_error=error,
        cutoff=CUT,
        grid=[float(grid[0]), float(grid[-1]), len(grid) - 1],
        probability_pad=PAD,
        groups=summaries,
        joint_ratio_outer=quotient(grid, floors["13"], floors["5"]),
        exploratory_log_ratios={
            "all_0.895": float(contrasts[0].sum()),
            "13_0.7_5_1.3": float(
                contrasts[1, homes == 13].sum() + contrasts[2, homes == 5].sum()
            ),
            "13_1.3_5_0.7": float(
                contrasts[2, homes == 13].sum() + contrasts[1, homes == 5].sum()
            ),
        },
        occasions=occasions,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
