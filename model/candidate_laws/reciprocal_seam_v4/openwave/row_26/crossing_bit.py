"""Which single local detector reports only the conserved change?"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..row_23.neutral_balance import (
    B,
    F,
    ID,
    P,
    Q,
    Q_AFTER,
    WORDS,
    basis,
    flat,
    pull,
    steady_basis,
    swap,
)

OUT = Path(__file__).with_suffix(".json")
INPUTS = OUT.with_name("offset_inputs.json")


def crossing(j):
    """Equal zero, equal four, symmetric unequal and odd on a crossing."""
    empty, full = [np.diag([int(w[j] == w[j + 1] == t) for w in WORDS]) for t in (0, 4)]
    return empty, full, ID - empty - full - P[j], P[j]


@lru_cache(maxsize=1)
def matched():
    """Each column pairs with an effect. Real and imaginary parts are stacked."""
    _, d = steady_basis()
    assert d.nrows() == 4
    return d.transpose()


def exact_rows(effects):
    return flat(effects, 128) * matched()


def certificate():
    """All matrix elements for the two local reductions in the charge sector."""
    c = exact_rows([P[2]])
    b = exact_rows([P[1]])
    assert exact_rows([P[2], P[1]]).rank() == 2
    for u, q in ((ID, Q), (B, Q_AFTER)):

        def row(x):
            return exact_rows([pull(u, x)])

        assert row(q) == 2 * (c + 2 * b)
        for k in range(6):
            assert all(row(e).is_zero() for e in basis([k]))
        for j in (1, 3):
            e0, e4, s, o = crossing(j)
            assert row(e0) == row(e4) == c - b
            assert row(s) == b - 2 * c and row(o) == b
            # Off-diagonal components in the symmetric/odd basis.
            z = np.diag([int(w[j] == 0) - int(w[j + 1] == 0) for w in WORDS])
            assert row(z).is_zero() and row(1j * z @ swap(j)).is_zero()
            assert [int(x.trace().real) for x in (e0, e4, s, o)] == [4, 4, 6, 6]
    return {
        "dimension": 4,
        "local_rank": 2,
        "one_site_rank": 0,
        "at_both_appointments": ["c-b", "c-b", "b-2c", "b"],
        "uniform_weights_out_of_20": [4, 4, 6, 6],
    }


def launch_directions():
    """Decode rational witnesses listed by the three occupied positions."""
    d = json.loads(INPUTS.read_text())
    seq = [tuple(4 * int(i in p) for i in range(6)) for p in combinations(range(6), 3)]
    ix = [seq.index(w) for w in WORDS]
    directions = {}
    for k, w in d["directions"].items():
        re, im = np.array(w["numerator"]).reshape(2, 20, 20)
        directions[k] = (re + 1j * im)[np.ix_(ix, ix)] / w["denominator"]
    directions["R"] = directions["W"] - directions["F"]
    # Take an independent matched direction invisible to all the local prices.
    ns = exact_rows([P[2], P[1]]).nullspace()[0]
    v = np.array((matched() * ns).transpose().tolist()[0], dtype=float).reshape(
        2, 20, 20
    )
    n = v[0] + 1j * v[1]
    assert np.linalg.norm(n) > 0
    directions["N"] = n / np.linalg.norm(n)
    for k in ("W", "Z"):
        directions[k + "+N"] = directions[k] + directions["N"]
    for x in directions.values():
        assert np.max(abs(F @ x @ F.conj().T - x)) < 1e-11
        assert np.max(abs(x - x.conj().T)) < 1e-11 and abs(x.trace()) < 1e-11
        assert np.max(abs(np.linalg.eigvalsh(x))) / 4096 < 1 / 20
        # Both exterior marginal differences vanish, including off-diagonals.
        for u in (ID, B):
            for e in basis([0, 1, 4, 5]):
                assert abs(np.vdot(e, u @ x @ u.conj().T)) < 1e-11
    return directions


def response(c, b):
    return c - b, c - b, b - 2 * c, b


def bit_probability(c, b):
    return Fraction(11, 30) + (c + 2 * b) / 3


def modular(c, b):
    """Expectation changes against the same blank, in nats."""
    return {
        "bit": float((c + 2 * b) / 3) * log(19 / 11),
        "three_labels": float(2 * (b - c)) * log(4 / 3),
        "four_labels": float(2 * (c - b)) * log(3 / 2),
    }


def experiments():
    """Terminal joint parity and equality readout on separate fresh replicas."""
    rng = np.random.default_rng(2026121681)
    trials = 2**35
    signals = launch_directions()
    radius = sqrt(log(2 * len(signals) * 4 * 2 * 2 / 0.01) / (2 * trials)) + 1e-12
    rows = []
    for k, x in signals.items():
        change = x / 2048
        c, b = [float(np.vdot(p, change).real) for p in (P[2], P[1])]
        price = float(np.vdot(Q, change).real * pi / 8)
        for phase, u in enumerate((ID, B)):
            for j in (1, 3):
                labels = crossing(j)
                panels = []
                for sign in (-1, 1):
                    rho = u @ (ID / 20 + sign * change / 2) @ u.conj().T
                    probs = np.array([np.vdot(p, rho).real for p in labels])
                    assert (
                        abs(
                            probs[3]
                            + sum(probs[:2]) / 6
                            - bit_probability(sign * c / 2, sign * b / 2)
                        )
                        < 1e-13
                    )
                    counts = rng.multinomial(trials, probs)
                    # A recorded yes is a supplied thinning of equal outcomes.
                    kept = rng.binomial(int(sum(counts[:2])), 1 / 6)
                    panels.append([*map(int, counts), int(kept)])
                dif = np.subtract(*panels[::-1]) / trials
                obs = dif[3] + dif[4]
                wrong = dif[3] + sum(dif[:2]) / 2
                target = 4 * price / (3 * pi)
                assert abs(obs - target) < 2 * radius
                assert abs(wrong - c) < 2 * radius
                rows.append(
                    dict(
                        arm=k,
                        phase=phase,
                        link="23" if j == 1 else "45",
                        panels=panels,
                        bit=obs,
                        expected_bit=target,
                        half_equal=wrong,
                        price=price,
                        modular=modular(c, b),
                    )
                )
    return dict(
        seed=2026121681,
        copies_per_panel=trials,
        simultaneous_99_error_per_difference=2 * radius,
        counts_order=["00", "44", "symmetric", "odd", "kept_equal"],
        samples=rows,
    )


def receipt():
    return {
        "scope": "Terminal readout on supplied stationary differences with both exteriors matched.",
        "exact": certificate(),
        **experiments(),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
