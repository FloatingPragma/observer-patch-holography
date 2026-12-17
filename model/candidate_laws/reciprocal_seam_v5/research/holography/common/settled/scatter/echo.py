"""The action and modular phase on three delivered alternatives, including the blank."""

import json
from math import log, sqrt

import numpy as np

from . import delivery as d
from . import path
from . import phase as ph

SEED = 202612171322
TRIALS = 1 << 24
K = ph.K
ACTIVE = np.diag([1.0, 1.0, 0.0])
RHO = np.diag([0.25, 0.25, 0.5])
SWAP = path.visit(1, 3) * 2
PAIR = ((0, 2), (1, 3))
COMPLEMENT = ((0, 1), (2, 3))
LEFT = (0, 2)
RIGHT = (4, 6)


def basis(pairs):
    e = ph.I
    return np.stack(
        [(e[:, i] - e[:, j]) / sqrt(2) for i, j in pairs] + [d.EVEN[:, 2]], axis=1
    )


def coherent(pair):
    # A single neutral gives -i |active> + |blank> after two splits.
    i, j = pair
    return path.visit(i, 4) + path.visit(i, 5) + path.visit(4, j)


def strip(seq):
    return ph.raw(seq) * np.exp(1j * ph.E * len(seq))


def pulse(edges):
    return ph.pulse(edges) * np.exp(1j * ph.E)


def budget(schedule, start):
    # Derivative under a common rescaling of every scheduled exchange,
    # with the common electric offset removed. Count all routing pulses.
    v = start.copy()
    price = np.zeros((3, 3), complex)
    for links in schedule:
        gen = ph.gen(links) - ph.E * ph.I
        price += v.conj().T @ gen @ v
        v = pulse(links) @ v
    return price / K, v


def packed(seq):
    return [(i,) for i in seq]


def schedules(pairs, seq):
    if pairs == COMPLEMENT:
        return [LEFT, RIGHT], [ph.LINKS], [LEFT, (4,)]
    route = ph.reverse(seq) + SWAP + seq
    toggle = packed(route)
    return [ph.LINKS] + toggle + [ph.LINKS] + toggle, [ph.LINKS, ph.LINKS], [ph.LINKS]


def quadrature(pre, port, out):
    result = []
    for n in (0, 3):
        gate = strip(ph.reverse(pre)) @ strip(path.visit(*port) * n)
        result.append(float(abs((gate @ out)[port[0]]) ** 2))
    return np.array(result)


def test_bank(pairs, seq, rng):
    code = basis(pairs)
    w = strip(seq)
    back = strip(ph.reverse(seq))
    d.close(back @ w, ph.I, 2e-11)
    arrived = w @ code
    plan, control, omit = schedules(pairs, seq)
    full, last = budget(plan, arrived)
    _, untoggled = budget(control, arrived)
    _, missing = budget(omit, arrived)
    d.close(last, arrived @ np.diag([-1j, -1j, 1]), 5e-11)
    if pairs == COMPLEMENT:
        d.close(full, 2 * ACTIVE, 5e-11)
        d.close(untoggled, last, 5e-11)
    selected = np.zeros_like(full)
    for index, use in enumerate(
        (LEFT, RIGHT) if pairs == COMPLEMENT else (ph.LINKS, ph.LINKS)
    ):
        vec = arrived if index == 0 or pairs == COMPLEMENT else w @ strip(SWAP) @ code
        selected += vec.conj().T @ (ph.gen(use) - ph.E * ph.I) @ vec / K
    d.close(selected, 2 * ACTIVE, 5e-11)
    rows = []
    for k, pair in enumerate(pairs):
        pre = coherent(pair)
        ideal = (code[:, 2] - 1j * code[:, k]) / sqrt(2)
        d.close(strip(pre)[:, pair[0]], ideal)

        def read(out, k=k, pre=pre, pair=pair):
            val = back @ (out[:, 2] - 1j * out[:, k]) / sqrt(2)
            return quadrature(pre, pair, val)

        p = read(last)
        d.close(p, np.array([0.5, 1]), 5e-11)
        active = last[:, k]
        blank = last[:, 2]
        dephased = (
            quadrature(pre, pair, back @ active) + quadrature(pre, pair, back @ blank)
        ) / 2
        d.close(dephased, np.array([0.5, 0.5]), 5e-11)
        rows.append(
            {
                "open_counts": rng.binomial(TRIALS, np.clip(p, 0, 1)).tolist(),
                "mark_counts": rng.binomial(TRIALS, np.clip(dephased, 0, 1)).tolist(),
                "comparison": read(untoggled).tolist(),
                "omit": read(missing).tolist(),
                "prepare_route_count": len(pre),
                "analyzer_extra": 3 * len(path.visit(*pair)),
            }
        )
    return {
        "route_visits_before": len(seq),
        "readback_visits": len(ph.reverse(seq)),
        "interval_layers": len(plan),
        "interval_exchange_price_in_k_eigenvalues": np.linalg.eigvalsh(full).tolist(),
        "interval_price_in_k_means": np.diag(full).real.tolist(),
        "selected_price_in_k": np.diag(selected).real.tolist(),
        "registration_cost_per_layer": ph.E,
        "comparisons": rows,
    }


def reader():
    # Diagonals by location after adjoint transport. Add two quadratures
    # for each unordered pair, without a controlled preparation label.
    code = basis(COMPLEMENT)
    effects = [np.diag([int(i == j) for i in range(3)]) for j in range(3)]
    for i, port in enumerate(COMPLEMENT):
        for n in (0, 3):
            gate = strip(ph.reverse(coherent(port))) @ strip(path.visit(*port) * n)
            row = (gate @ code)[port[0]]
            effects.append(np.outer(row.conj(), row))
    for n in (0, 1):
        turn = strip(path.move(0, 1))
        op = turn @ strip(path.phase(1) * n)
        hit = op[:2] @ code
        effects.append(hit.conj().T @ hit)
    rows = np.array(effects).reshape(-1, 9)
    database = np.c_[rows.real, rows.imag]
    assert np.linalg.matrix_rank(database) == 9
    return np.array(effects)


def run():
    data = path.checks()
    rng = np.random.default_rng(SEED)
    test = {}
    for name, pairs in (("swapped", PAIR), ("complement", COMPLEMENT)):
        test[name] = [
            test_bank(pairs, seq, rng)
            for seq in [(), *(ph.word(c) for c in ph.codes())]
        ]
    # Fit the modular step from the sharp alphabet and the two phase quadratures.
    counts = rng.multinomial(TRIALS, np.diag(RHO))
    gap = log(2 * counts[2] / sum(counts[:2]))
    avg = (
        np.array(
            [
                row["open_counts"]
                for bank in test["complement"]
                for row in bank["comparisons"]
            ]
        ).mean(axis=0)
        / TRIALS
    )
    angle = float(np.arctan2(2 * avg[1] - 1, 2 * avg[0] - 1))
    return {
        "manifest": data["manifest"],
        "extract": data["extract"],
        "seed": SEED,
        "trials": TRIALS,
        "sharp_d_b_blank": counts.tolist(),
        "spectrum_gap": gap,
        "measured_angle": angle,
        "modular_step": angle / gap,
        "predicted_step": 2 * K / log(2),
        "readout_singular": [
            float(x) for x in np.linalg.svd(reader().reshape(9, 9), compute_uv=False)
        ],
        "banks": test,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
