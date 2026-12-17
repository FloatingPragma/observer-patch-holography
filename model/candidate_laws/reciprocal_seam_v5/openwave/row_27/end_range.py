"""Recover a finite guide length and predict the opposite end from home questions."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from ..row_30 import wave

OUT = Path(__file__).with_suffix(".json")
SEED = 202612171548
STOPS, HELD = 32, 48
TRAIN_N, HELD_N = 2**36, 2**22
BANKS = 3 * (5 * STOPS + 2 * HELD)
TRAIN_EPS, HELD_EPS = 1 / 80000, 1 / 625


def follow(guide, phase=0.0, mark=False):
    """First endpoint local launches, then independent transfers from each end."""
    u = guide.matrix(3)
    power = np.eye(len(u))
    source = np.exp(1j * phase) * np.array([1, -1, 1j, -1j])
    local, reserved = [], []
    for n in range(1, HELD + 1):
        power = u @ power
        if n <= STOPS:
            m, v = power[0, :2]
            arms = abs(m + source * v) ** 2 / 2
            if mark:
                arms[:] = (abs(m) ** 2 + abs(v) ** 2) / 2
            local.append([abs(m) ** 2, *arms])
        reserved.append([abs(power[-1, 0]) ** 2, abs(power[0, -1]) ** 2])
    return np.array(local), np.array(reserved).T


def moments(rates, eps):
    """Recover the complex return sequence up to a common frequency shift."""
    p, x, mx, y, my = rates.T
    c = (x - mx - 1j * (y - my)) / 2
    z = p[0] * p + c[0].conj() * c
    error = eps * (p + p[0] + sqrt(2) * (abs(c) + abs(c[0]))) + 3 * eps**2
    if min(p) <= eps or np.any(error >= abs(z)) or abs(c[0]) <= sqrt(2) * eps:
        raise ValueError("Unresolved quadrature.")
    if abs(abs(c[0]) ** 2 - p[0] * (1 - p[0])) > 4 * eps + 1e-12:
        raise ValueError("First visit is inconsistent with a coherent local pair.")
    angles = np.arcsin(error / abs(z))
    angles[0] = 0
    err = eps / (np.sqrt(p) + np.sqrt(p - eps))
    err += np.sqrt(p) * angles.cumsum()
    values = np.sqrt(p) * np.exp(-1j * np.angle(z).cumsum())
    return np.r_[1, values], np.r_[0, err]


def fit(rates, eps):
    """Gram support and one-step translation from terminal reports alone."""
    m, err = moments(rates, eps)
    n = len(rates)
    diff = np.arange(n)[None, :] - np.arange(n)[:, None]
    all_m = np.r_[m, m[:0:-1].conj()]
    gram = all_m[diff]
    width = float(err[abs(diff)].sum(axis=1).max())
    vals, vecs = np.linalg.eigh(gram)
    select = vals > width + 1e-10
    if not np.any(select) or min(vals) < -width - 1e-10:
        raise ValueError("Inconsistent return matrix.")
    w = vecs[:, select] / np.sqrt(vals[select])
    start = w.conj().T @ gram[:, 0]
    step = w.conj().T @ all_m[diff + 1] @ w
    left, _, right = np.linalg.svd(step)
    return start / np.linalg.norm(start), left @ right, float(min(vals[select])), width


def pulse(start, step):
    """Far-end probability from the first arrival onward. No travel dates supplied."""
    n = len(start)
    states = [start]
    for _ in range(n - 2 + HELD):
        states.append(step @ states[-1])
    q, _ = np.linalg.qr(np.column_stack(states[: n - 1]), mode="complete")
    return abs(q[:, -1].conj() @ np.column_stack(states[n - 1 :])) ** 2


def compare(anchor, reverse, eps):
    """The reverse samples are the odd visits 1 through 2*rank-3."""
    n = len(reverse) + 1
    offsets = np.arange(2 - n, n, 2)
    errors = abs(reverse - anchor)
    matches = offsets[errors <= 2 * eps]
    if len(matches) != 1:
        raise ValueError("No unique shift.")
    lag = int(matches[0])
    return (n - lag) // 2, (n + lag) // 2, float(np.partition(errors, 1)[1])


def schedule(forecast, first):
    return np.pad(forecast, (first - 1, 0))[:HELD]


def infer(rates, crossings):
    start, step, smallest, width = fit(rates, TRAIN_EPS)
    shape = pulse(start, step)
    n = len(start)
    reserve = np.ones_like(crossings, dtype=bool)
    reserve[0, n - 2] = False
    reserve[1, : 2 * n - 2 : 2] = False
    f, g, miss = compare(crossings[0, n - 2], crossings[1, : 2 * n - 2 : 2], HELD_EPS)
    prediction = np.array([schedule(shape, k) for k in (f, g)])
    return {
        "resolved_dimension": n,
        "last_resolved_eigenvalue": smallest,
        "gram_error": width,
        "arrival": [f, g],
        "closest_other_shift_error": miss,
        "held": int(reserve.sum()),
        "max_held_error": float(abs(prediction - crossings)[reserve].max()),
        "waveform": shape.tolist(),
    }


def mirrors(guide):
    """Separate copies. Ask at one interior visit and once at the sender."""
    powers = [np.eye(len(wave.PATH))]
    for i in range(33):
        powers.append(guide.steps[i % 3] @ powers[-1])
    scans = []
    for sender, offset in ((0, -2), (11, 0)):
        for target in range(1, 5):
            trials = []
            for n in range(1, 12):
                stop = 3 * n + offset
                local = 0
                for t in range(1, stop):
                    if not {target - 1, target}.intersection(
                        guide.calendar[(t - 1) % 3]
                    ):
                        continue
                    local += 1
                    back = powers[stop][sender] @ powers[t][target].conj()
                    hit = abs(back * powers[t][target, sender]) ** 2
                    trials.append((n - 1, local, float(hit)))
            # Earliest sender response and then earliest mirror appointment.
            first = next(k for k, row in enumerate(trials) if row[-1] > 1e-10)
            scans.append(
                {
                    "sender": sender,
                    "target": target,
                    "extra_visits": trials[first][0],
                    "target_visit": trials[first][1],
                    "joint": trials[first][2],
                    "scanned": len(trials),
                    "earlier_max": max((v[-1] for v in trials[:first]), default=0.0),
                }
            )
    return scans


def report():
    reg = wave.registration()
    rng = np.random.default_rng(SEED)
    arms = []
    for f in (None, -1, 0):
        home, target = follow(wave.Guide(reg, f))
        trained = rng.binomial(TRAIN_N, home)
        counted = rng.binomial(HELD_N, target)
        arms.append(
            {
                "field": f,
                "home": trained.tolist(),
                "transfer": counted.tolist(),
                **infer(trained / TRAIN_N, counted / HELD_N),
            }
        )
    return {
        "manifest": reg["manifest_sha256"],
        "central": reg["central_sha256"],
        "homes": wave.PATH,
        "seed": SEED,
        "local_n": TRAIN_N,
        "transfer_n": HELD_N,
        "local_error": TRAIN_EPS,
        "transfer_error": HELD_EPS,
        "local_columns": ["home", "+X", "-X", "+Y", "-Y"],
        "transfer_rows": ["1118 to 1105", "1105 to 1118"],
        "arms": arms,
        "colour_mirrors": mirrors(wave.Guide(reg, None)),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")
