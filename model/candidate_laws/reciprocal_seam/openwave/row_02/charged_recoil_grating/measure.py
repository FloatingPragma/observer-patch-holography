"""Correlated recoil and target exchange work on an archived, electrically dressed birth."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import json
from math import cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_04.released_phase import WIRING, WIRING_SHA256, load_chart, prepare


HERE = Path(__file__).resolve().parent
N = 5
TARGET = [1557806150, 1557806857, 1557806859, 1557806856, 1557806904]
REFERENCE = [1557806151, 1557806148, 1557806192, 1557806168, 1557806884]
PARK_COLOUR = [1557806904, 1557806884, 1557806887]
SHOTS = 1 << 20
SEED = 202612102


def build_words(chart):
    limbs = [t for t in prepare(chart, False) if t.left_at_birth == 5]
    assert sum(t.amplitude**2 for t in limbs) == Fraction(1, 2)

    def serialize(limb):
        return tuple(limb.stocks[s] for s in chart.sites), tuple(
            limb.field.read(*e) for e in chart.edges
        )

    origin = serialize(limbs[0])
    assert all(serialize(limb) == origin for limb in limbs)
    assert (TARGET[0], REFERENCE[0]) == chart.source

    def swap(word, a, b):
        labels, flux = map(list, word)
        ia, ib = chart.sites.index(a), chart.sites.index(b)
        edge, orientation = (a, b) if a < b else (b, a), 1 if a < b else -1
        i = chart.edges.index(edge)
        move = swap_term(labels[ia], labels[ib], orientation * flux[i])
        labels[ia], labels[ib], flux[i] = move.left, move.right, orientation * move.flux
        return tuple(labels), tuple(flux)

    def cycle(word, rail):
        for a, b in reversed(list(pairwise(rail))):
            word = swap(word, a, b)
        return word

    word = origin
    for a, b in [*pairwise(PARK_COLOUR), (PARK_COLOUR[0], PARK_COLOUR[1])]:
        word = swap(word, a, b)
    zero = word
    words = {}
    for x in range(N):
        for y in range(N):
            labels, flux = word
            assert [p for p, s in zip(chart.sites, labels) if s == 5] == [TARGET[x]]
            assert [p for p, s in zip(chart.sites, labels) if s == 4] == [REFERENCE[y]]
            charge = dict.fromkeys(chart.sites, Fraction(0))
            for (a, b), f in zip(chart.edges, flux, strict=True):
                charge[a] += f
                charge[b] -= f
                terms = repair_terms(
                    labels[chart.sites.index(a)], labels[chart.sites.index(b)], f
                )
                assert (
                    len(terms) == 1 and terms[0].flux == f and terms[0].amplitude == 1
                )
            assert list(charge.values()) == [CHARGE_THIRDS[s] for s in labels]
            words[x, y] = word
            word = cycle(word, REFERENCE)
        assert word == words[x, 0]
        word = cycle(word, TARGET)
    assert word == zero and len(set(words.values())) == N * N

    costs = np.empty((N, N), dtype=object)
    electric = np.empty((N, N), dtype=object)
    for (x, y), w in words.items():
        # Independently check the dressed permutation and its electrical returns on every word.
        assert cycle(w, TARGET) == words[(x + 1) % N, y]
        assert cycle(w, REFERENCE) == words[x, (y + 1) % N]
        for j, (a, b) in enumerate(pairwise(TARGET)):
            moved = j + 1 if x == j else j if x == j + 1 else x
            assert swap(w, a, b) == words[moved, y]
        electric[x, y] = sum(f * f / 18 for f in w[1])
        costs[x, y] = 8 * (int(x == 0) - int(y == 0)) ** 2 + electric[x, y]
    assert len({words[x, 0][1] for x in range(N)}) == N
    assert all((electric[:, y] == electric[:, 0]).all() for y in range(N))
    scan = sum(np.roll(costs, (-s, -s), axis=(0, 1)) for s in range(N))
    assert np.array_equal(scan - scan[0, 0], 16 * (1 - np.eye(N, dtype=int)))
    return np.array(electric[:, 0], float), scan


def simulate():
    manifest_path = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    manifest = sha256(manifest_path.read_bytes()).hexdigest()
    assert manifest == json.loads(WIRING.read_text())["manifestSHA256"]
    assert sha256(WIRING.read_bytes()).hexdigest() == WIRING_SHA256
    chart = load_chart()
    electrical, scan = build_words(chart)
    ids = np.arange(N)
    phases = 2 * pi * ids / N
    basis = np.exp(1j * np.outer(ids, phases)) / sqrt(N)
    # Uniform pure preparations have probability 1/25 when selected from the sharp pair.
    assert np.isclose(abs(basis[0, 0] ** 2) ** 2, 1 / 25)
    dwell = pi / 16
    output = np.exp(-1j * dwell * np.asarray(scan - scan[0, 0], float)) / N
    joint = abs(basis.conj().T @ output @ basis.conj()) ** 2
    target_columns = output @ basis.conj()
    herald = joint.sum(axis=0)
    opposite = (-ids) % N
    np.testing.assert_allclose(
        joint[opposite, ids], [0.36, 0.16, 0.16, 0.16, 0.16], atol=1e-13
    )
    np.testing.assert_allclose(joint.sum() - joint[opposite, ids].sum(), 0, atol=1e-13)
    # No collision phase: the two local shift meters both give zero.
    idle = abs(basis.conj().T @ (np.ones((N, N)) / N) @ basis.conj()) ** 2
    assert np.isclose(idle[0, 0], 1)
    target_columns /= np.sqrt(herald)
    rng = np.random.default_rng(SEED)
    joint_counts = rng.multinomial(SHOTS, joint.ravel()).reshape(N, N)

    identity = np.eye(N)
    kinetic = np.zeros((N, N))
    loads = np.zeros(N)
    current = np.zeros((N, N), complex)
    bonds = []
    for i, j in pairwise(range(N)):
        odd = (identity[i] - identity[j]) / sqrt(2)
        kinetic += np.outer(odd, odd)
        loads[[i, j]] += 8
        flow = np.zeros((N, N), complex)
        flow[i, j], flow[j, i] = -0.5j, 0.5j
        current += flow
        bonds.append((odd, flow))
    h = kinetic + np.diag(loads + electrical)
    xop = np.diag(ids)
    np.testing.assert_allclose(current, 1j * (h @ xop - xop @ h))
    neutral_input = basis[:, 0]
    assert np.linalg.norm(kinetic @ neutral_input) < 1e-13

    # Full joint readout on fresh copies at each of four enrolled bonds. Each individual
    # weight is a supplied one-gap register. In the one-tag subspace its unitary exchanges
    # |odd,0 weight> and |even,1 weight>, preserving their local parity-plus-weight energy.
    store = np.eye(4)[[0, 2, 1, 3]]
    budget = np.diag([0, 1, 1, 2])
    np.testing.assert_array_equal(store.T @ budget @ store, budget)
    gain_records, current_records = [], []
    for odd, flow in bonds:
        counts = rng.multinomial(SHOTS, herald)
        prob = abs(odd @ target_columns) ** 2
        gains = rng.binomial(counts, prob)
        gain_records.append([counts.tolist(), gains.tolist()])
        counts = rng.multinomial(SHOTS, herald)
        # Score the two signed current eigenstates as +1/2 and -1/2, and the
        # unoccupied bond as zero. Their projectors are (4J² ± 2J)/2.
        p_plus = np.real(
            np.sum(
                target_columns.conj() * ((2 * flow @ flow + flow) @ target_columns),
                axis=0,
            )
        )
        p_minus = np.real(
            np.sum(
                target_columns.conj() * ((2 * flow @ flow - flow) @ target_columns),
                axis=0,
            )
        )
        draws = [
            rng.multinomial(n, [p, m, 1 - p - m]).tolist()
            for n, p, m in zip(counts, p_plus, p_minus)
        ]
        current_records.append(draws)

    # 40 bounded branch-by-bond energy and current means, simultaneous >=99%.
    def summarize(recoil):
        work, velocity, err_w, err_v = 0.0, 0.0, 0.0, 0.0
        for (ns, gains), draws in zip(gain_records, current_records):
            w_n = ns[recoil]
            work += gains[recoil] / w_n
            pos, neg, rest = draws[recoil]
            v_n = pos + neg + rest
            velocity += (pos - neg) / (2 * v_n)
            err_w += sqrt(log(8000) / (2 * w_n))
            err_v += sqrt(log(8000) / (2 * v_n))
        return {
            "work": [work - err_w, work + err_w],
            "current": [velocity - err_v, velocity + err_v],
        }

    readings = {int(k): summarize(int((-k) % N)) for k in range(-2, 3)}
    u = 1 - cos(2 * pi / N)
    rate = [readings[1]["work"][i] / u for i in (0, 1)]
    held_work = [a * (1 - cos(4 * pi / N)) for a in rate]
    held_current = [a * sin(4 * pi / N) for a in rate]
    for measured, predicted in [("work", held_work), ("current", held_current)]:
        low, high = readings[2][measured]
        assert low < predicted[1] and predicted[0] < high
    shell_ratio = (4 * pi / N) * readings[2]["current"][1] / readings[2]["work"][0]
    assert shell_ratio < 1 and readings[2]["current"][1] < readings[1]["current"][0]
    np.testing.assert_allclose(abs(target_columns) ** 2, 1 / N)
    spectra = []
    for k in (0, 1, 2):
        psi = target_columns[:, (-k) % N]
        y = expm(-1j * h * pi / 2) @ psi
        spectra.append(
            {
                "target_bin": k,
                "mean_work": float(np.vdot(psi, kinetic @ psi).real),
                "current": float(np.vdot(psi, current @ psi).real),
                "bin_survival_at_half_transfer": float(
                    abs(np.vdot(basis[:, k], y)) ** 2
                ),
                "energy_std": float(
                    np.linalg.norm(h @ psi - np.vdot(psi, h @ psi) * psi)
                ),
                "half_electric_rate_bin_survival": float(
                    abs(
                        np.vdot(
                            basis[:, k],
                            expm(-1j * (h - np.diag(electrical / 2)) * pi / 2) @ psi,
                        )
                    )
                    ** 2
                ),
            }
        )
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=manifest,
        wiring_sha256=WIRING_SHA256,
        target_path=TARGET,
        neutral_recoil_path=REFERENCE,
        parked_colour_via=PARK_COLOUR,
        matched_dwell=dwell,
        shots_per_bank=SHOTS,
        seed=SEED,
        energy_electric_by_charged_site=electrical.tolist(),
        charge_label_five_at_only_one_target_by_construction=True,
        joint_counts_target_rows_neutral_columns=joint_counts.tolist(),
        joint_opposite_fraction=int(joint_counts[opposite, ids].sum()) / SHOTS,
        independently_redrawn_fraction=float(herald @ herald),
        matter_only_opposite_fraction=1 / N,
        stores_by_bond_total_and_one_gap_counts=gain_records,
        local_currents_by_bond_plus_minus_zero=current_records,
        inferred_source_scale=rate,
        held_plus_two_work=held_work,
        held_plus_two_current=held_current,
        readings_by_target_bin=readings,
        positive_shell_ratio_upper=shell_ratio,
        held_over_first_velocity_upper=readings[2]["current"][1]
        / readings[1]["current"][0],
        exact_diagnostics=spectra,
    )


def compare(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            compare(a[k], b[k])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for actual, saved in zip(a, b, strict=True):
            compare(actual, saved)
    elif isinstance(a, float):
        assert np.isclose(a, b, rtol=2e-10, atol=2e-12), (a, b)
    else:
        assert a == b, (a, b)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = json.dumps(simulate(), indent=2)
    if args.verify:
        compare(json.loads(data), json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified 25 Gauss-dressed words, opposite recoil bins, target work, current and held shell test."
        )
    else:
        print(data)
