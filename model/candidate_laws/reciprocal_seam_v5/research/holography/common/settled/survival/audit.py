"""Direct AC marks for a short, independently checked survival relay."""

import json
from fractions import Fraction as F
from hashlib import sha256
from math import pi, sin

import numpy as np

from ..scatter import path

SEED = 202612171359
N = 6
B = 5
DEPTH = 18
M = 1 << 12
CAL = 1 << 17
K = pi / 4
DILUTION = 0.5


def integers(depth=DEPTH):
    # Count by propagating separate lists of surviving prefixes forward.
    def counts(i):
        a = {i: 1}
        for _ in range(depth):
            z = {}
            for j, num in a.items():
                for step in (0, -1, 1, 0):
                    if 0 < j + step < N:
                        z[j + step] = z.get(j + step, 0) + num
            a = z
        return sum(a.values())

    h = [0] + [counts(i) for i in range(1, N)] + [0]
    g = [0] + [h[i - 1] + 2 * h[i] + h[i + 1] for i in range(1, N)] + [0]
    return h, g


def expected(depth=DEPTH, reflect=False):
    h, g = integers(depth)
    loss = 1 - F(sum(g), 4 * sum(h))
    if reflect:
        h, g = [1] * (N + 1), [4] * (N + 1)
    mass = [a * b for a, b in zip(h[1:-1], g[1:-1], strict=True)]
    mass = [F(a, sum(mass)) for a in mass]

    def visits(start):
        # Across each edge the path has exactly one net crossing or zero.
        v = [F(0)] * (B + 1)
        for j in range(B - 1, 0, -1):
            v[j] = (int(j >= start) + v[j + 1] * h[j] / g[j + 1]) * g[j] / h[j + 1]
        return v[1:B]

    resist = [F(1, h[i] * h[i + 1]) for i in range(1, 4)]
    first = resist[-1] / sum(resist)
    stay = 1 - F(h[5], g[4])
    return (
        np.array([visits(i) for i in (1, 3)], float),
        np.array(mass, float),
        float(loss),
        float(first * stay**3),
    )


class Tape:
    """Two consecutive sharp positions at AC. Keep their exact consumption."""

    def __init__(self, rng):
        u = path.sky.product((2,))[2:4, 2:4]
        assert abs(abs(u) ** 2 - 0.5).max() < 1e-12
        self.rng = rng
        self.pairs = 0
        self.sha = sha256()
        self.preview = []

    def marks(self, n):
        raw = self.rng.integers(2, size=(n, 2), dtype=np.uint8)
        self.sha.update(raw.tobytes())
        self.pairs += n
        return raw[:, 0].astype(np.int8) - raw[:, 1].astype(np.int8), raw


def proposals(tape, site, n, d, examples=False):
    pos = np.full(n, site, np.int16)
    live = np.arange(n)
    first = np.empty(n, np.int8)
    shown = [[] for _ in range(6)] if examples else []
    for t in range(d + 1):
        if t == d:
            penultimate = len(live)
        step, marks = tape.marks(len(live))
        if t == 0:
            first[:] = step
        for j, k in enumerate(live[: len(shown)]):
            if k < len(shown):
                shown[k].append("".join("A" if a else "C" for a in marks[j]))
        z = pos[live] + step
        pos[live] = z
        live = live[(z > 0) & (z < N)]
    if examples:
        tape.preview.append(
            {"site": site, "length": d + 1, "strings": [" ".join(v) for v in shown]}
        )
    return first[live], penultimate


def clock(rng, site):
    # Local ruler and polarized signs are a separate calibration.
    polar = sin(site * pi / (2 * N))
    p = float(path.sky.response(1, [0, 0, polar], path.sky.effects(False, "Z"))[0])
    gaps = np.zeros(CAL, dtype=np.int32)
    dis = pairs = 0
    while len(gaps):
        n = len(gaps)
        a, b = rng.random((2, n)) < p
        c, d = rng.integers(2, size=(2, n), dtype=np.int8)
        gaps += c - d
        dis += int((a != b).sum())
        gaps = gaps[(a == b) & (gaps != 0)]
        pairs += n
    return [dis, pairs]


def calibration(tape):
    # Uniform mixture by equal allocation. Two independent halves per centre.
    left, right = [], []
    before = tape.pairs
    for site in range(1, N):
        live = proposals(tape, site, CAL, DEPTH - 1)[0]
        long, eligible = proposals(tape, site, CAL, DEPTH)
        left.append(len(live))
        right.append((eligible, len(long)))
    counts = np.array(left) * np.array(right)[:, 1]
    bulk = counts / counts.sum()
    total, kept = map(int, np.array(right).sum(axis=0))
    life = total / (total - kept)
    ticks = [clock(tape.rng, i) for i in range(B)]
    gate = np.array([t[0] / ticks[0][0] for t in ticks[1:]])
    return (
        bulk,
        life,
        gate,
        {
            "h": left,
            "prefix_and_next": right,
            "clock_disagreements_pairs": ticks,
            "raw_pairs": tape.pairs - before,
            "bulk": bulk.tolist(),
            "lifetime": life,
            "gates": gate.tolist(),
        },
    )


def walk(tape, reflect=False, m=M, depth=DEPTH):
    # Two independent cohorts per launch, one for each binary terminal answer.
    pos = np.repeat([1, 1, 3, 3], m)
    count = np.zeros((len(pos), B - 1), np.int32)
    early = np.zeros(len(pos), bool)
    pool = [np.array([], np.int8) for _ in range(B)]
    bills = np.zeros((B - 1, 3), np.int64)
    before = tape.pairs
    index = np.arange(len(pos))
    while len(index):
        current = pos[index]
        count[index, current - 1] += 1
        early[index] |= (current == 1) & (count[index, 3] == 0)
        for j in range(1, B):
            group = index[current == j]
            n = len(group)
            if not n:
                continue
            if reflect:
                step = tape.marks(n)[0]
                pos[group] = np.maximum(1, j + step)
                bills[j - 1] += n
                continue
            while len(pool[j]) < n:
                length = 1 << 15
                accepted, _ = proposals(tape, j, length, depth, not bills[j - 1, 0])
                pool[j] = np.r_[pool[j], accepted]
                bills[j - 1, :2] += (length, len(accepted))
            pos[group] = j + pool[j][:n]
            pool[j] = pool[j][n:]
            bills[j - 1, 2] += n
        index = index[pos[index] != B]
    assert bills[:, 2].sum() == count.sum()
    visits = count.reshape(2, 2, m, B - 1).sum(axis=2)
    return visits, {
        "visits": visits.tolist(),
        "raw_pairs": tape.pairs - before,
        "offered_accepted_used": bills.tolist(),
        "joint": float(np.mean(early[2 * m :] & (count[2 * m :, 3] >= 4))),
    }


def drops(v, bulk, life, gate, unit=K):
    x = pi * np.arange(1, B) / N
    f = -2 / np.tan(x)
    # The first variation of q at zero stream density, using the registered reference.
    h = gate * v / (2 * unit * life * bulk[: B - 1])
    return -np.diff(h / np.cos(x / 2)) / np.diff(f)


def station(rng, visits, bulk, life, gate, sign):
    # Active and blank cohorts bracket the response at shift +/-1/2.
    # Each report, including every repeated visit, enters the denominator.
    ref = np.rint(2 * M * K * life * bulk[: B - 1] / DILUTION).astype(np.int64)
    logs = []
    for s in (-1, 1):
        active = sum(visits[j, 0] for j in range(2) if sign[j] == s)
        blank = sum(visits[j, 1] for j in range(2) if sign[j] != s)
        active = np.broadcast_to(active, ref.shape)
        blank = np.broadcast_to(blank, ref.shape)
        a = rng.binomial(active, gate)
        b = rng.binomial(blank, gate)
        yes = a + rng.binomial(active + blank - a - b + ref, 0.5)
        n = ref + active + blank
        q = yes / n
        weak = (yes - n / 2) / (ref * DILUTION)
        logs.append(
            {
                "active": active.tolist(),
                "blank": blank.tolist(),
                "reference": ref.tolist(),
                "forwarded_active": a.tolist(),
                "forwarded_blank": b.tolist(),
                "votes": yes.tolist(),
                "offered": n.tolist(),
                "q": q.tolist(),
                "weak": weak.tolist(),
            }
        )
    h = np.subtract(logs[1]["weak"], logs[0]["weak"])
    x = pi * np.arange(1, B) / N
    return {
        "logs": logs,
        "response": (-np.diff(h / np.cos(x / 2)) / np.diff(-2 / np.tan(x))).tolist(),
    }


def run():
    reg = path.checks()
    tape = Tape(np.random.default_rng(SEED))
    pi_hat, T, gate, cal = calibration(tape)
    cases = {}
    for reflects in (False, True):
        actual, log = walk(tape, reflects)
        forecast, pi0, loss, joint = expected(reflect=reflects)
        estimate = actual.mean(axis=1) / M
        assert abs(log["joint"] - joint) < 0.025
        assert np.max(abs(estimate / forecast - 1)) < 0.10
        log.update(
            {
                "predicted_joint": joint,
                "predicted": forecast.tolist(),
                "observed": estimate.tolist(),
            }
        )
        mass = pi0 if reflects else pi_hat
        for name, sign in (("transfer", (1, -1)), ("loading", (1, 1))):
            g = station(tape.rng, actual, mass, T, gate, sign)
            g["forecast"] = drops(
                sign @ forecast, pi0, 1 / loss, np.cos(pi * np.arange(1, B) / 12)
            ).tolist()
            g["constant_clock"] = drops(
                sign @ estimate, mass, T, np.ones(B - 1)
            ).tolist()
            g["unit_count"] = drops(sign @ estimate, mass, T, gate, 1.0).tolist()
            log[name] = g
        cases["reflect" if reflects else "survive"] = log
    # Repeat a smaller cohort at the full 2n² depth. No shortened
    # horizon is used for its rejection, and no occupation formula is sampled.
    m = 256
    depth = 2 * N * N
    full, log = walk(tape, m=m, depth=depth)
    v, _, _, p = expected(depth)
    log.update(
        {
            "predicted_joint": p,
            "predicted": v.tolist(),
            "observed": (full.mean(axis=1) / m).tolist(),
            "M": m,
            "depth": depth,
        }
    )
    cases["full_depth"] = log
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "seed": SEED,
        "M": M,
        "CAL": CAL,
        "n": N,
        "depth": DEPTH,
        "proposals": tape.preview,
        "calibration": cal,
        "runs": cases,
        "pairs": tape.pairs,
        "walk_and_calibration_turns": 2 * tape.pairs,
        "AC_exchange_excess": 2 * K * tape.pairs,
        "extra_clock_answers": 4 * sum(k for _, k in cal["clock_disagreements_pairs"]),
        "marked_ac_sha256": tape.sha.hexdigest(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
