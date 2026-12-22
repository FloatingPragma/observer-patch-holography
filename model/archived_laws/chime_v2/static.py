"""Two-way tests of a static optical interpretation of local corner signals."""

from __future__ import annotations

from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from ..chime import clock, conditioning, memory, ticks
from . import meters

HERE = Path(__file__).parent
ROOT = HERE / "static_data"
PAIRS = list(combinations(range(4), 2))
ROUTES = list(permutations(range(4), 2))
TRIALS = 16
KICK = 4096
THRESHOLD = 22
COUPLES = 2048


def _sites(log):
    a, b, c = log["faces"][0]
    partner = log["neighbors"][0][0]
    (d,) = set(log["faces"][partner]) - {a, b}
    homes = [0, partner, log["neighbors"][0][1]]
    homes.append(
        next(j for j in log["neighbors"][partner] if {a, d}.issubset(log["faces"][j]))
    )
    assert len(set(homes)) == 4
    return np.array([a, b, c, d]), np.array(homes)


def _clocks(log, tape, homes, rng):
    gates = memory.reports_at_gates(log, tape)[homes]
    states = [clock._prepare(g) for g in gates]

    def ask(r, n):
        return rng.binomial(clock.SHOTS, clock._ask(r, n))

    counts = np.array([[ask(r, n) for n in np.eye(3)] for r in states])
    u = 2 * counts / clock.SHOTS - 1
    likelihood = np.array(
        [
            [[ask(states[k], n) for n in clock._extrema(u[i], u[j])] for k in (i, j)]
            for i, j in PAIRS
        ]
    )
    # Reference word and separate calibration, then new words for each active launch.
    bits, times = [], []
    for i, r in enumerate(states + [np.eye(2) / 2]):
        n = clock._unit(u[i]) if i < 4 else np.eye(3)[0]
        p = clock._ask(r, n)
        prob = [p, p, 0.5, 0.5]
        bits.append(np.packbits(rng.random((clock.COUPLES, 4)) < prob))
        if i < 4:
            # Tallies restart at the launch. Read the accumulated ticks on each mark.
            raw = rng.random((3, TRIALS, 4 * COUPLES, 4)) < prob
            times.append(np.packbits(raw, axis=-1).squeeze(-1))
    return dict(
        gates=gates,
        counts=counts,
        likelihood=likelihood,
        calibration=np.array(bits),
        spin=np.stack(times).reshape(12, TRIALS, 4 * COUPLES),
    )


def _transport(log, tape, sites, rng):
    # Conditional continuations at the seal, after averaging over number tickets.
    basis = conditioning.modes(log)
    fit = meters.read(log, tape, basis)
    V, B = basis[1:]
    area = memory.chart(log)[1]
    Q = np.column_stack((np.sqrt(area / area.sum()), V))
    n = len(Q)
    a = 12 * 5 * TRIALS
    z = rng.standard_normal((n, 2, a))
    q = np.linalg.cholesky(fit["cov"]) @ z + fit["means"][..., None]
    x, p = (Q @ q[:, i] for i in (0, 1))
    src, dst = np.repeat(sites[np.array(ROUTES)], 5 * TRIALS, axis=0).T
    signs = rng.choice([-1, 1], size=(12, 5, TRIALS))
    signs[:, 0] = 0
    signs[:, 1] = 1
    signs[:, 2] = -1
    idx = np.arange(a)
    p[src, idx] += KICK * signs.ravel()
    echo = np.zeros((12, TRIALS), dtype=bool)
    paths = np.empty((12, 5, TRIALS, 4, 2))
    edge = csr_matrix(B)
    h = memory.H
    for r in range(4):
        p -= h / 2 * (edge.T @ (edge @ x))
        x += h * p
        p -= h / 2 * (edge.T @ (edge @ x))
        for j, site in enumerate((src, dst)):
            read = p[site, idx] + rng.normal(size=a) / np.sqrt(2)
            paths[:, :, :, r, j] = read.reshape(12, 5, TRIALS)
            x[site, idx] += rng.normal(size=a) / np.sqrt(2)
        # The relay compares its pointer only to the previously calibrated quiet trace.
        residual = paths[:, 4, :, r, 1] - paths[:, 0, :, r, 1].mean(axis=1)[:, None]
        fire = (~echo) & (abs(residual) > THRESHOLD)
        pulse = np.zeros((12, 5, TRIALS))
        pulse[:, 4] = fire * np.sign(residual) * KICK
        p[dst, idx] += pulse.ravel()
        echo |= fire
    return dict(signs=signs, paths=paths)


def acquire(log, tape):
    level = log["level"]
    m = memory.settings(level)[1]
    sites, homes = _sites(log)
    seed = 489819 + level
    rng = np.random.default_rng(seed)
    stamp = ticks.Receipts(log)
    for _ in range(m):
        stamp.close()
    stamp.first()
    for _ in range(4):
        stamp.close()
    return dict(
        level=level,
        homes=homes,
        sites=sites,
        seed=seed,
        preparation=sha256(tape["edge"].tobytes() + tape["rate"].tobytes()).hexdigest(),
        **stamp.packet(),
        **_transport(log, tape, sites, rng),
        **_clocks(log, tape, homes, rng),
    )


def _crossing(diff):
    mask = abs(diff) > THRESHOLD
    return np.where(mask.any(axis=-1), mask.argmax(axis=-1) + 1, 0)


def _ticks(words):
    # A byte represents two observed signs followed by the two independent tally bits.
    value = np.zeros(words.shape[:2], dtype=int)
    delta = value.copy()
    result = []
    for j, byte in enumerate(words.transpose(2, 0, 1), 1):
        delta += ((byte >> 5) & 1).astype(int) - ((byte >> 4) & 1)
        reset = (((byte >> 7) & 1) != ((byte >> 6) & 1)) | (delta == 0)
        value += reset
        delta[reset] = 0
        if j % COUPLES == 0:
            result.append(value.copy())
    return np.stack(result, axis=-1)


def _matrix(values):
    D = np.zeros((4, 4))
    for key, v in zip(ROUTES, values, strict=True):
        D[key] = v
    return D


def _defect(D):
    return float(
        D[0, 1] ** 2 + D[2, 3] ** 2 - sum(D[i, j] ** 2 for i in (0, 1) for j in (2, 3))
    )


def decode(raw):
    level = int(raw["level"])
    ticks.verify(raw, memory.settings(level)[1], 4, 20 * 4**level)
    data = raw["paths"]
    signs = raw["signs"]
    out = data[:, 4, :, :, 1] - data[:, 0, :, :, 1].mean(axis=1)[:, None, :]

    def returning(i):
        cal = np.where(
            signs[:, i, :, None] > 0,
            data[:, 1, :, :, 0].mean(axis=1)[:, None, :],
            data[:, 2, :, :, 0].mean(axis=1)[:, None, :],
        )
        return data[:, i, :, :, 0] - cal

    back = returning(4)
    initial, final = _crossing(out), _crossing(back)
    if not np.all((initial > 0) & (final > initial)):
        raise ValueError("relay missed or premature")

    def read(series, counts):
        return np.take_along_axis(series, (counts - 1)[..., None], axis=2)[..., 0]

    known = np.unpackbits(raw["calibration"], axis=1).reshape(5, clock.COUPLES, 4)
    rates = (
        np.array([clock._ticks(bit.astype(bool))[0] for bit in known]) / clock.COUPLES
    )
    actual = _ticks(raw["spin"])
    rate_by_origin = rates[np.array(ROUTES)[:, 0]]
    spin = read(actual, final) / (2 * COUPLES * rate_by_origin[:, None])
    legs = _matrix(final.mean(axis=1) / 2)
    timing = _matrix(spin.mean(axis=1))
    u = 2 * raw["counts"] / clock.SHOTS - 1
    likelihood = [
        clock._distance(u[i], u[j], c, clock.SHOTS)
        for (i, j), c in zip(PAIRS, raw["likelihood"])
    ]
    measured = np.array([v["measured"] for v in likelihood])
    se = np.array([v["se"] for v in likelihood])
    direct = np.array([legs[i, j] for i, j in PAIRS])
    expected = measured[0] * direct / direct[0]
    errors = (measured[1:] - expected[1:]) / np.hypot(
        se[1:], se[0] * direct[1:] / direct[0]
    )
    return dict(
        level=level,
        homes=raw["homes"].tolist(),
        corners=raw["sites"].tolist(),
        marked=final.size,
        false_alarms=int(np.count_nonzero(_crossing(returning(3)))),
        wrong_sign=int(
            np.sum(np.sign(read(out, initial)) != signs[:, 4])
            + np.sum(np.sign(read(back, final)) != signs[:, 4])
        ),
        return_range=[int(final.min()), int(final.max())],
        largest_passive=float(np.max(abs(returning(3)))),
        weakest_return=float(np.min(abs(read(back, final)))),
        max_leg_asymmetry=int(np.max(abs(final - 2 * initial))),
        optical_steps=legs.tolist(),
        optical_clock=timing.tolist(),
        exact_defect=_defect(legs),
        paired_defect=_defect((timing + timing.T) / 2),
        paired_rate=(rates[:-1] / rates[-1]).tolist(),
        predicted_rate=np.sqrt(1 - (u * u).sum(axis=1)).tolist(),
        clock_error=float(np.max(abs(timing - legs))),
        likelihood=measured.tolist(),
        predicted_from_echo=expected.tolist(),
        held_z=errors.tolist(),
    )


def audit(level):
    folder = HERE / "records" / str(level)
    log = json.loads((folder / "home.json").read_text())
    with np.load(folder / "meter.npz") as archive:
        preparation = dict(archive)
    prefix = sha256(preparation["edge"].tobytes() + preparation["rate"].tobytes())
    sites, homes = _sites(log)
    with np.load(ROOT / f"{level}.npz") as raw:
        if int(raw["level"]) != level or str(raw["preparation"]) != prefix.hexdigest():
            raise ValueError("unmatched monitor history")
        np.testing.assert_array_equal(raw["sites"], sites)
        np.testing.assert_array_equal(raw["homes"], homes)
        np.testing.assert_array_equal(
            raw["gates"], memory.reports_at_gates(log, preparation)[homes]
        )
        # The last recorded probe on the original tape lies outside the preparation.
        # Only the conditional prefix and the indicated continuations are being tested.
        return decode(dict(raw))


if __name__ == "__main__":
    ROOT.mkdir(exist_ok=True)
    for L in range(4):
        folder = HERE / "records" / str(L)
        home = json.loads((folder / "home.json").read_text())
        with np.load(folder / "meter.npz") as tape:
            answers = acquire(home, dict(tape))
        print(decode(answers), flush=True)
        np.savez_compressed(ROOT / f"{L}.npz", **answers)
