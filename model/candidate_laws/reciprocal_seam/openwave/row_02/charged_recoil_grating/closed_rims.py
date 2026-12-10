"""Repeat the recoil and work experiment on two actual ten-owner closed rings."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import json
from math import cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from . import measure as open_path
from ....electric import CHARGE_THIRDS, swap_term
from ...row_04.released_phase import load_chart, prepare

HERE = Path(__file__).resolve().parent
TARGET = [
    1557806850,
    1557806145,
    1557806147,
    1557806144,
    1557804672,
    1557804864,
    1557804352,
    1557806464,
    1557806848,
    1557806851,
]
REFERENCE = [
    1557806862,
    1557806863,
    1557806861,
    1557806853,
    1557806898,
    1557806910,
    1557806905,
    1557806858,
    1557806859,
    1557806857,
]
LOAD = [
    [1557806150, 1557806857, 1557806862, 1557806850],
    [1557806151, 1557806150, 1557806857, 1557806862],
]
N = len(TARGET)
SHOTS = 1 << 24
SEED = 202612103
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def loop(path):
    return list(pairwise([*path, path[0]]))


def enrolled_edges():
    return [
        *loop(TARGET),
        *loop(REFERENCE),
        (TARGET[0], REFERENCE[0]),
        *pairwise(LOAD[0]),
        *pairwise(LOAD[1]),
    ]


def enroll(folder, edges=None):
    assert sha256((folder / "manifest.json").read_bytes()).hexdigest() == MANIFEST
    data = folder / "material"
    keys = np.memmap(data / "keys.u64", dtype="<u8", mode="r")
    seams = np.memmap(data / "neighbors.u32", dtype="<u4", mode="r").reshape(-1, 3)
    reverse = np.memmap(data / "reverse.u8", dtype="u1", mode="r").reshape(-1, 3)
    rows = np.memmap(data / "rows.u8", dtype="u1", mode="r").reshape(-1, 48)
    electric = np.memmap(data / "electric.i8", dtype="i1", mode="r").reshape(-1, 8)
    core = np.memmap(data / "core-mask.u8", dtype="u1", mode="r")
    receipt = []
    if edges is None:
        edges = enrolled_edges()
    for a, b in edges:
        i, j = (int(keys.searchsorted(np.uint64(k))) for k in (a, b))
        assert keys[i] == a and keys[j] == b and core[i] and core[j]
        (s,) = np.flatnonzero(seams[i] == j)
        t = reverse[i, s]
        assert seams[j, t] == i and reverse[j, t] == s
        assert rows[i, 7] & (1 << s) and rows[j, 7] & (1 << int(t))
        ranks = [
            int.from_bytes(rows[h, 8 + 2 * k : 10 + 2 * k].tobytes(), "little")
            for h, k in [(i, int(s)), (j, int(t))]
        ]
        assert ranks[0] == ranks[1] > 0
        f = int(electric[i, s])
        assert f != -128 and f == -int(electric[j, t])
        receipt.append(
            [
                a,
                b,
                int(s),
                int(t),
                ranks[0],
                int(rows[i, 4 + s]),
                int(rows[j, 4 + t]),
                f,
            ]
        )
    return {
        "manifest_sha256": MANIFEST,
        "participant_rows": [
            int(keys.searchsorted(np.uint64(p))) for p in TARGET + REFERENCE
        ],
        "oriented_gates_owner_peer_slots_rank_receipts_flux": receipt,
    }


def records(lo, hi):
    chart = load_chart()
    limb = next(t for t in prepare(chart, False) if t.left_at_birth == 5)
    edges = sorted(set(chart.edges) | {tuple(sorted(e)) for e in enrolled_edges()})
    labels = {p: 0 for p in TARGET + REFERENCE}
    labels.update(limb.stocks)
    flux = {e: limb.field.read(*e) if e in chart.edges else Fraction() for e in edges}

    def step(state, a, b):
        ls, fs = (v.copy() for v in state)
        sign = 1 if a < b else -1
        e = tuple(sorted((a, b)))
        term = swap_term(ls[a], ls[b], sign * fs[e])
        ls[a], ls[b], fs[e] = term.left, term.right, sign * term.flux
        return ls, fs

    def cycle(state, rail):
        for a, b in reversed(list(pairwise(rail))):
            state = step(state, a, b)
        return state

    anchor = (labels, flux)
    for route in LOAD:
        gates = list(pairwise(route))
        for a, b in gates + gates[-2::-1]:
            anchor = step(anchor, a, b)
    labels, flux = anchor
    assert (
        labels[TARGET[0]] == 5
        and labels[REFERENCE[0]] == 4
        and all(labels[p] == 0 for p in TARGET[1:] + REFERENCE[1:])
    )
    states = {0: anchor}
    for direction, last in [(1, hi), (-1, lo)]:
        for n in range(0, last, direction):
            states[n + direction] = step(
                states[n], TARGET[n % N], TARGET[(n + direction) % N]
            )
    electric = {}
    for n, (ls, fs) in states.items():
        assert ls[TARGET[n % N]] == 5 and ls[REFERENCE[0]] == 4
        gauss = dict.fromkeys(ls, Fraction())
        for (a, b), f in fs.items():
            gauss[a] += f
            gauss[b] -= f
        assert gauss == {p: CHARGE_THIRDS[s] for p, s in ls.items()}
        electric[n] = sum(f * f / 18 for f in fs.values())

    def winding(n):
        return [
            int(
                (states[n][1][tuple(sorted((a, b)))] - flux[tuple(sorted((a, b)))])
                * (1 if a < b else -1)
            )
            for a, b in loop(TARGET)
        ]

    assert winding(N) == [3] * N and winding(-N) == [-3] * N
    assert electric[N] + electric[-N] - 2 * electric[0] == N
    returned = states[N]
    for a, b in reversed(loop(TARGET)):
        returned = step(returned, b, a)
    assert returned == anchor
    neutral = anchor
    for a, b in loop(REFERENCE):
        neutral = step(neutral, a, b)
    assert neutral == anchor
    # All grating transports are addressable, reversible tree scans on an open cut.
    # Verify their action including the link word, also in neighbouring winding sectors.
    for w in [-1, 0, 1]:
        for x in range(N):
            word = states[N * w + x]
            for y in range(N):
                before = word
                cost = Fraction()
                for _ in range(N):
                    ls, fs = word
                    cost += 8 * (
                        bool(ls[TARGET[0]]) - bool(ls[REFERENCE[0]])
                    ) ** 2 + sum(f * f / 18 for f in fs.values())
                    word = cycle(cycle(word, TARGET), REFERENCE)
                assert word == before
                assert cost == sum(electric[w * N + j] for j in range(N)) + (
                    0 if x == y else 16
                )
                word = cycle(word, REFERENCE)
    echoes = {}
    rng = np.random.Generator(np.random.PCG64(202612104))
    for m in [1, 3, 9]:
        before = {
            states[w * N][1][tuple(sorted(TARGET[:2]))]: 1 / sqrt(m) for w in range(m)
        }
        after = {
            states[(w + 1) * N][1][tuple(sorted(TARGET[:2]))]: 1 / sqrt(m)
            for w in range(m)
        }
        overlap = sum(a * after.get(k, 0) for k, a in before.items())
        assert abs(overlap - (m - 1) / m) < 1e-14
        chance = (1 + overlap) / 2
        echoes[str(m)] = {
            "plus": chance,
            "counts": int(rng.binomial(1 << 20, chance)),
            "copies": 1 << 20,
        }
    return electric, {
        "clockwise_round_trip": winding(N),
        "opposite_round_trip": winding(-N),
        "neutral_round_trip_electric_change": 0,
        "clockwise_electric_work": str(electric[N] - electric[0]),
        "opposite_electric_work": str(electric[-N] - electric[0]),
        "symmetric_second_difference": str(
            electric[N] + electric[-N] - 2 * electric[0]
        ),
        "winding_echo_by_uniform_reference_width": echoes,
        "charged_reverse_restores": returned == anchor,
    }


def run():
    marked = json.loads((HERE / "closed-enrollment.json").read_text())
    assert marked["manifest_sha256"] == MANIFEST
    assert [
        r[:2] for r in marked["oriented_gates_owner_peer_slots_rank_receipts_flux"]
    ] == [list(e) for e in enrolled_edges()]
    assert len(set(TARGET + REFERENCE)) == 2 * N
    electric, winding = records(-60, 100)
    phase = np.exp(2j * pi * np.outer(np.arange(N), np.arange(N)) / N) / sqrt(N)
    scan = -np.ones((N, N))
    np.fill_diagonal(scan, 1.0)
    output = scan / N
    conditioned = output @ phase.conj()
    herald = np.sum(abs(conditioned) ** 2, axis=0)
    conditioned /= np.sqrt(herald)
    rng = np.random.Generator(np.random.PCG64(SEED))
    assert np.allclose(herald, [0.64] + [0.04] * 9)
    np.testing.assert_allclose(abs(conditioned) ** 2, 1 / N)
    # Adjacent endpoints at the real closing seam belong to different winding records.
    # Each single-occupation word appears in one two-word block of its local dressed swap.
    counts_by_link = []
    for a in range(N):
        b = (a + 1) % N
        overlap = conditioned[a].conjugate() * conditioned[b] if b else np.zeros(N)
        odd = (abs(conditioned[a]) ** 2 + abs(conditioned[b]) ** 2) / 2 - overlap.real
        empty = 1 - abs(conditioned[a]) ** 2 - abs(conditioned[b]) ** 2
        plus = (1 - empty) / 2 + overlap.imag
        pos = rng.multinomial(SHOTS, herald)
        weight = rng.binomial(pos, np.clip(odd, 0, 1))
        flow = []
        for n, p, q in zip(rng.multinomial(SHOTS, herald), plus, empty):
            flow.append(rng.multinomial(n, [p, 1 - q - p, q]).tolist())
        counts_by_link.append(
            {
                "neutral_heralds_for_weight": pos.tolist(),
                "weight_raised": weight.tolist(),
                "positive_negative_zero_current": flow,
            }
        )

    def means(k):
        index = (-k) % N
        e = v = se = sv = 0.0
        for r in counts_by_link:
            ns = r["neutral_heralds_for_weight"][index]
            e += r["weight_raised"][index] / ns
            se += 1 / ns
            p, m, z = r["positive_negative_zero_current"][index]
            v += (p - m) / (2 * (p + m + z))
            sv += 1 / (p + m + z)
        # Two means at ten neutral outcomes plus one pre-kick contrast, with joint coverage above 99%.
        return (
            [e - sqrt(se * log(10000) / 2), e + sqrt(se * log(10000) / 2)],
            [v - sqrt(sv * log(10000) / 2), v + sqrt(sv * log(10000) / 2)],
        )

    def sub(a, b):
        return [a[0] - b[1], a[1] - b[0]]

    def avg(a, b):
        return [(x + y) / 2 for x, y in zip(a, b)]

    e0 = means(0)[0]
    by_bin = {}
    for k in range(1, 5):
        ep, vp = means(k)
        em, vm = means(-k)
        by_bin[k] = {
            "work_even": sub(avg(ep, em), e0),
            "current_odd": [x / 2 for x in sub(vp, vm)],
        }
    rate = [e / (1 - cos(2 * pi / N)) for e in by_bin[1]["work_even"]]
    for k in (2, 3, 4):
        rec = by_bin[k]
        rec["predicted_work_from_first"] = [a * (1 - cos(2 * pi * k / N)) for a in rate]
        rec["predicted_current_from_first"] = [a * sin(2 * pi * k / N) for a in rate]
        for a, b in [
            (rec["work_even"], rec["predicted_work_from_first"]),
            (rec["current_odd"], rec["predicted_current_from_first"]),
        ]:
            assert a[1] > b[0] and b[1] > a[0]
    # For an unwrapped momentum and a fixed, translated input momentum distribution,
    # expectation of any convex dispersion has nonnegative second differences.
    # The common zero-energy comparison cancels from this particular contrast.
    m2, m3, m4 = (avg(means(k)[0], means(-k)[0]) for k in (2, 3, 4))
    convex = [m4[0] - 2 * m3[1] + m2[0], m4[1] - 2 * m3[0] + m2[1]]
    assert convex[1] < 0 and by_bin[4]["current_odd"][1] < by_bin[3]["current_odd"][0]
    incoming_counts = []
    incoming_contrast = 0
    for j in range(N):
        visibility = 1 / N if j < N - 1 else 0
        positive, negative, empty = rng.multinomial(
            SHOTS, [1 / N + visibility, 1 / N - visibility, 1 - 2 / N]
        )
        incoming_counts.append([int(positive), int(negative), int(empty)])
        incoming_contrast += (positive - negative) / (2 * SHOTS)
    # Add the independent pre-kick contrast to the simultaneous error budget.
    error = sqrt(N * log(10000) / (2 * SHOTS))
    contrast_interval = [incoming_contrast - error, incoming_contrast + error]
    packet_inverse = [1 / rate[1], 1 / rate[0]]
    hopping_inverse = [contrast_interval[0] / rate[1], contrast_interval[1] / rate[0]]
    assert (
        contrast_interval[0] < 0.9 < contrast_interval[1]
        and hopping_inverse[0] < 1 < hopping_inverse[1]
    )
    coh = []
    for k in (0, 1, 2, 3, 4):
        psi = conditioned[:, (-k) % N]
        c = np.vdot(psi[:-1], psi[1:])
        assert abs(c - 0.9 * np.exp(2j * pi * k / N)) < 1e-12
        coh.append([c.real, c.imag])
    # Closed release on the winding cover, with one full contact action per unit.
    # Native jump amplitudes have range one. Both truncations are checked; the
    # Dyson bound below uses the interaction picture of the exact diagonal.
    coast = {}
    for scale in (1, 0.5):
        results = []
        for pad in (30, 50):
            n = np.arange(-pad, N + pad)
            H = diags(
                [
                    np.full(len(n) - 1, -0.5),
                    [17 + scale * float(electric[i]) for i in n],
                    np.full(len(n) - 1, -0.5),
                ],
                [-1, 0, 1],
                format="csc",
            )
            values = []
            for k in (0, 1, 2, 3, 4):
                initial = np.zeros(len(n), complex)
                initial[pad : pad + N] = conditioned[:, (-k) % N]
                after = expm_multiply((-1j * pi / 2) * H, initial)
                shifted = np.vdot(after[:-1], after[1:])
                values.append([float(shifted.real), float(shifted.imag)])
            results.append(values)
        np.testing.assert_allclose(*results, atol=3e-11, rtol=0)
        coast[str(scale)] = results[1]
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": MANIFEST,
        "two_physical_rims": [TARGET, REFERENCE],
        "load_routes": LOAD,
        "preparation": "one turn, ten uniform dressed words; incoming winding sharp on the open cut",
        "neutral_recoil_probabilities": herald.tolist(),
        "true_shift_real_imag_immediately_after": coh,
        "signed_recoil_bins_in_fourier_order": [0, 1, 2, 3, 4, 5, -4, -3, -2, -1],
        "winding": winding,
        "number_of_trials_per_bond_and_instrument": SHOTS,
        "seed": SEED,
        "inferred_work_scale": rate,
        "incoming_true_shift_contrast": contrast_interval,
        "pre_kick_interference_counts_by_gateway": incoming_counts,
        "inverse_packet_first_kinetic_secant": packet_inverse,
        "contrast_corrected_inverse_hopping_coefficient": hopping_inverse,
        "by_kick": by_bin,
        "second_difference_work_at_bins_2_3_4": convex,
        "coasting_true_shift_real_imag_at_first_half_transfer_by_field_coefficient": coast,
        "counts": counts_by_link,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--archive",
        type=Path,
        help="recheck individual gateways in the mounted level202-r7904 directory",
    )
    p.add_argument("--enroll", action="store_true")
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if args.archive:
        enrolled = enroll(args.archive)
        if args.enroll:
            print(json.dumps(enrolled, indent=2))
            raise SystemExit
        assert enrolled == json.loads((HERE / "closed-enrollment.json").read_text())
    output = json.dumps(run(), indent=2)
    if args.verify:
        open_path.compare(
            json.loads(output), json.loads((HERE / "closed-readings.json").read_text())
        )
        print(
            "Verified real ten-gateway circuits, winding ledger and four signed charged-work comparisons."
        )
    else:
        print(output)
