"""BD as inside, AC as outside. Three independent checks of the entropy coefficient."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import log, pi, sqrt

import numpy as np

from .check import HERE, dynamics, stream, verify

INSIDE = (1, 3)
OUTSIDE = (0, 2)
N = 1 << 26
SEED = 2026121704


def read_forks():
    rows = np.load(HERE / "examples.npz", allow_pickle=False)["fork"]
    assert len(set(rows["index"].flatten())) == len(rows) * 4
    by = {0: Counter(), 2: Counter()}
    for r in rows:
        bg, letter = verify("fork", r)
        by[bg][letter] += 1
    return by


def fresh(bg=0, remove=False):
    """Both linear extensions of the last two appointments, with the original tapes."""
    edges = [(0, 1), OUTSIDE, INSIDE]
    initial = [4 if not bg else 5] + [3 * bg] * 3
    for ordered in (edges, [edges[0], INSIDE, OUTSIDE]):
        active = [e for e in ordered if not remove or e != OUTSIDE]
        st = dynamics.primary(initial, active, [0] * len(active))
        result = {}
        for (word, flux, tape), amp in st.items():
            assert set(flux) == {0}
            loads = [dynamics.LOADS[w] for w in word]
            pos = loads.index(1)
            D = next((x[2], x[3]) for x in tape if x[:2] == INSIDE) + (loads[3],)
            assert pos not in result
            prob = F(1, 2 ** sum(x[2] != x[3] for x in tape))
            assert abs(float(prob) - abs(amp) ** 2) < 2e-15
            result[pos] = (prob, D)
        if ordered == edges:
            start = result
        else:
            assert result == start
    return start


def charge_signal(letter, edge, visits=1):
    """Only a vacancy and a 4, or two vacancies. Zero internal field."""
    labels = {w: 4 * int(w == letter) for w in edge}
    sector = dynamics.Sector([edge], labels, [0])
    tape = sector.launch()
    E = float((tape.conj() @ sector.hamiltonian @ tape).real)
    prob = sum(
        abs(z) ** 2
        for word, z in zip(sector.words, sector.evolve(visits), strict=True)
        if word != sector.initial
    )
    return E, float(prob)


def frequencies():
    values = {}
    for i, name in enumerate("ABCD"):
        item = {}
        for key, edge in (("BD", INSIDE), ("AC", OUTSIDE)):
            E, f = charge_signal(i, edge)
            _, g = charge_signal(i, edge, 2)
            _, h = charge_signal(i, edge, 4)
            assert (
                abs(E - (i in edge) * pi / 4) < 5e-15
                and abs(f - (i in edge) / 2) < 5e-15
            )
            assert abs(g - (i in edge)) < 5e-15 and abs(h) < 5e-15
            item[key] = {"energy": E, "turns_1_2_4": [f, g, h]}
        values[name] = item
    return values


def trial():
    """Separate sharp primary and detector cohorts, with deliberate held redistributions."""
    bank = frequencies()
    gen = np.random.default_rng(SEED)
    out = {}
    for name, weights in {
        "reference": [4, 4, 4, 4],
        "across": [3, 5, 4, 4],
        "held": [5, 1, 2, 8],
        "inside": [4, 2, 4, 6],
        "outside": [2, 4, 6, 4],
        "reverse": [5, 4, 4, 3],
    }.items():
        p = np.array(weights) / 16
        x = p[1] + p[3]
        ref = [1 - x, p[1], p[3]]
        exact = []
        for edge in ("BD", "AC"):
            exact.append(
                sum(
                    k * bank[v][edge]["turns_1_2_4"][0]
                    for k, v in zip(p, "ABCD", strict=True)
                )
            )
        shots = np.r_[gen.multinomial(N, ref), gen.binomial(N, exact)]
        observed = shots / N
        assert np.max(abs(observed - np.r_[ref, exact])) < 4 / sqrt(N)
        predicted = np.array([2 * observed[4], 2 * observed[3]])
        assert abs(predicted[1] - sum(observed[1:3])) < 12 / sqrt(N)
        assert abs(predicted[0] - observed[0]) < 12 / sqrt(N)
        entropy = -sum(x * log(x) for x in ref)
        kl = sum(x * log(x / y) for x, y in zip(ref, (0.5, 0.25, 0.25), strict=True))
        assert abs(entropy + ref[0] * log(2) + kl - log(4)) < 1e-14
        out[name] = {
            "sixteenths": weights,
            "D_AC_B_D_then_BD_AC_flips": shots.tolist(),
            "H": entropy,
            "completion": float(ref[0] * log(2)),
            "deficit": kl,
        }
    return out


def companion():
    # Verify the conditioning across two independent actual fork schedules.
    by = read_forks()
    return {
        "manifest": stream.PIN,
        "events": by,
        "sharp": frequencies(),
        "one_visit": trial(),
        "seed": SEED,
        "per_setting_per_detector": N,
        "simultaneous_probability_bound": 2 * 5 * 6 * float(np.exp(-32)),
        "slope_per_unit_energy": 4 * log(2) / pi,
        "slope_per_outside_flip_loss": 2 * log(2),
        "effective_radius_in_a_unit_speed_homogeneous_flat_ball": 10 * log(2) / pi**2,
        "controls": {
            f"background{bg}_missingAC{int(cut)}": {
                "ABCD"[i]: [str(p), list(answers)]
                for i, (p, answers) in fresh(bg, cut).items()
            }
            for bg, cut in product((0, 2), (False, True))
        },
    }


if __name__ == "__main__":
    print(json.dumps(companion(), indent=2))
