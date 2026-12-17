"""Pulse, meter and charged boundary work from fork 204's own eight homes."""

import argparse
import json
from itertools import product
from math import log, pi
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, diags, eye
from scipy.sparse.linalg import expm_multiply, spsolve

from ..journey import electric as e
from . import phase

s = e.s
law = s.dynamics
HERE = Path(__file__).resolve().parent
SEATS = (5, 6, 7, 8)
ACTIVE = tuple(j for j in e.CONTACTS if 2 < j < 10)
PHASE = pi / 4
SLOPE = np.array([-0.5, -0.5, 0.5, 0.5])
SHAPE = np.array([0, 0, -1, 0, 1, 0, 0])
V = 10**12


def stocks(home):
    """Propagate supersets of possible outputs using only incoming reports."""
    raw = json.loads((s.HERE / "sites.json").read_bytes())
    rows = {r[0]: r for r in raw["rows"]}
    history = {}
    for i, row in rows.items():
        b = bytes.fromhex(row[3])
        for h, (j, rank) in enumerate(s.lens.links(row).items()):
            if not rank or (j in rows and i > j):
                continue
            line = b[4 + h]
            history[rank, i] = (j, line & 3, (line >> 2) & 3, row[5][h])
    labels = {j: {x[4]} for j, x in rows.items()}
    for (_, i), (j, a, b, field) in sorted(history.items()):
        terms = [
            t
            for x, y in product(labels[i], labels.get(j, range(7)))
            if law.LOADS[x] == a and law.LOADS[y] == b
            for t in law.write(x, y)
            if t.flux == field
        ]
        assert terms
        labels[i] = {t.left for t in terms}
        if j in rows:
            labels[j] = {t.right for t in terms}
    result = []
    for h in home:
        j = h - raw["base"]
        allowed = {w for w in labels[j] if law.LOADS[w] == bytes.fromhex(rows[j][3])[1]}
        assert len(allowed) == 1
        result.append(next(iter(allowed)))
    assert result == [2, 1, 0, 0, 0, 4, 1, 2]
    return result


def first(word, fields):
    edges = [(j, j + 1) for j in ACTIVE]
    t = law.Sector(
        edges, dict(zip(e.ALL, word, strict=True)), [fields[j] for j in ACTIVE]
    )
    n = len(t.words)
    assert n == 1680
    sharp = t.launch()
    unmarked = sharp.copy()
    weights = abs(sharp) ** 2
    initial = [
        t.work(sharp, [ACTIVE.index(j)])["exchange"] / (6 * PHASE) for j in range(3, 10)
    ]
    activation = np.zeros(7)
    marked = np.zeros(7)
    field_work = np.zeros(7)
    ids = np.arange(n)
    levels = np.array(t.fluxes, dtype=int) ** 2
    # The marked protocol has the entire stock read on each completed layer.
    for group in t.layers:
        H = diags(t.electric + len(group) * PHASE, format="csr")
        for k in group:
            j = ACTIVE[k] - 3
            perm = t.swaps[k]
            H -= csr_matrix((np.full(n, PHASE), (ids, perm)), shape=(n, n))
            activation[j] = t.work(unmarked, [k])["exchange"] / (6 * PHASE)
            marked[j] = weights @ (perm != ids)
        evolved = expm_multiply(-1j * H, unmarked)
        assert (
            abs(t.work(unmarked, group)["total"] - t.work(evolved, group)["total"])
            < 1e-11
        )
        unmarked = evolved
        before = weights.copy()
        for k in group:
            perm = t.swaps[k]
            diff = (t.electric - t.electric[perm]) / 2
            a = np.sqrt(PHASE**2 + diff**2)
            p = (PHASE * np.sin(a) / a) ** 2
            weights = (1 - p) * weights + p * weights[perm]
        for k in group:
            field_work[ACTIVE[k] - 3] = (weights - before) @ levels[:, k] / 108
    assert abs(weights.sum() - 1) < 1e-12
    assert np.max(abs(marked - activation)) < 1e-12
    return np.array([initial, marked, field_work])


def start(field, labels):
    runs = []
    for h in SEATS:
        word = labels.copy()
        word[8 - 3] = 0
        word[h - 3] = 4
        runs.append(first(word, field))
    slopes = np.tensordot(SLOPE, runs, axes=1)
    p = e.rate(1)[0] / e.DEN
    r = (1 - p) / 2
    assert np.max(abs(slopes[0] - SHAPE)) < 1e-12
    assert np.max(abs(slopes[1] - SHAPE * r)) < 1e-12
    assert np.max(abs(slopes[2])) < 1e-12
    expected = np.array([0, p, p * p, 0, p * p, p, 0]) / 108
    assert np.max(abs(np.array(runs)[:, 2] - expected)) < 1e-12
    return {
        "seats": SEATS,
        "units": [
            "launch_over_g",
            "first_gate_over_g",
            "monitored_electric_change_rad",
        ],
        "runs": np.array(runs).round(12).tolist(),
        "slopes": slopes.round(12).tolist(),
    }


def region(chain, fields, a=2, b=10):
    stay, swap, hops, active, levels, loss = chain
    dead = active & ((levels == a) | (levels == b))
    src = np.flatnonzero(~dead)
    probs = hops[src] / e.DEN
    kernel = coo_matrix(
        (np.r_[1 - probs, probs], (np.tile(src, 2), np.r_[stay[src], swap[src]])),
        shape=(e.N, e.N),
    ).tocsr()
    seats = np.array([[j in q for j in e.ALL] for _, q in e.STATES], int)
    base = np.array([fields[j] for j in range(3, 10)])
    net = np.cumsum(seats - [int(j in e.PLUS) for j in e.ALL], axis=1)[:, :-1]
    inc = np.tile((base + net) ** 2 - base**2, (len(e.CONTACTS), 1))
    goals = [~dead]
    worst = 0
    for j in (5, 7):
        hit = active & ~dead & (levels == j)
        partner = np.tile(seats[:, j - 3] + seats[:, j - 2], len(e.CONTACTS))
        assert partner[hit].max() == 1
        goals.extend([hit, hit & (partner == 0)])
        worst = max(worst, int(loss[hit].max()))
    rewards = np.column_stack((*goals, dead[:, None] * inc)).astype(np.int64)
    sol = spsolve(eye(e.N, format="csr") - kernel, rewards.astype(float))
    # Exact residual of quantized values, allowing one unit in every rounded probability.
    u = np.rint(sol * V).astype(np.int64)
    assert abs(u).max() < 500 * V
    z = u.astype(object)
    diff = z[swap] - z[stay]
    rhs = rewards.astype(object) * V
    err = abs((z - z[stay] - rhs) * e.DEN - hops[:, None] * diff) + abs(diff)
    err[dead] = abs(z[dead] - rhs[dead]) * e.DEN
    assert int(err.max()) * 10**10 < V * e.DEN
    assert u[:, 0].min() >= 0 and u[:, 0].max() < 399 * V
    assert np.max(abs(u[dead, 0])) == 0
    # Supersolution bound 400 implies errors below 4e-8 per entry.
    values = []
    for col, j in [(1, 5), (3, 7)]:
        assert a < j < b
        ids = [e.INDEX[i, e.PLUS] for i in (j, j + 1)]
        m = u[ids].mean(axis=0) / V
        values.append(np.r_[1 + m[col], 1 + m[col + 1], m[5:]])
    delta = values[1] - values[0]
    last = delta[2:]
    w = np.array(
        [(j - a) * (b - j) / (b - a) if a < j < b else 0 for j in range(3, 10)]
    )
    # Same convention in which the uncharged birth count is twice the flat weight.
    signed = delta[0] * log(2)
    work = w @ last / 108
    return {
        "birth_and_vacancy_subtraction_AC_BD": [
            v[:2].round(11).tolist() for v in values
        ],
        "activation_slope_over_g": round(delta[0], 11),
        "vacancy_excess_slope_over_g": round(delta[1], 11),
        "slope_at_one_bit_per_mark": round(signed, 12),
        "nats_loss_per_mark_bound": worst / e.DEN,
        "squared_field_slopes_at_exit": last.round(11).tolist(),
        "stopped_electric_change_slope_rad": round(last.sum() / 108, 12),
        "flat_weighted_slope_rad": round(work, 12),
        "stopped_nats_at_blank_normalization": round(8 * log(2) * work / pi, 12),
        "max_mean_comparisons": int(u[:, 0].max()) / V,
    }


def collect():
    raw = e.archive()
    word = stocks(raw["homes"])
    fields = raw["fields_right"]
    opening = start(fields, word)
    result = {}
    chains = {}
    for z in (4, -5, 0, -1):
        setting = fields | {9: z}
        chains[z] = e.process(setting)
        result[str(z)] = region(chains[z], setting)
    for a, b in ((4, -5), (0, -1)):
        assert all(
            np.array_equal(x, y) for x, y in zip(chains[a], chains[b], strict=True)
        )
    return {
        "archive": raw,
        "sites_sha256": s.PIN,
        "stock": word,
        "calibration": phase.calibrate(word),
        "opening": opening,
        "contact_order": e.CONTACTS,
        "cut_2_10_by_last_field": result,
        "other_cuts": {
            f"{a}-{b}": region(chains[4], fields, a, b)
            for a, b in ((2, 8), (3, 9), (4, 10), (4, 8))
        },
    }


def render():
    return json.dumps(collect(), indent=2) + "\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    path = HERE / "readings.json"
    text = render()
    if cli.parse_args().write:
        path.write_text(text)
    assert path.read_text() == text
    print("Eight-home activations and stopped field changes verified.")
