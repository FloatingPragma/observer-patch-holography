"""Energy, breakup and persistence of three colour changes on a ten-owner ring."""

import argparse
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import ceil, floor, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
import sympy as sp

from ....electric import CHARGE_THIRDS, swap_term
from ...row_02.charged_recoil_grating import closed_rims as rims

HERE = Path(__file__).resolve().parent
N = len(rims.TARGET)
SHOTS = 2**22
DELTA = sqrt(log(2 * 128 / 0.01) / (2 * SHOTS)) + 2**-32


def read(label, probability):
    p = round(float(np.clip(probability, 0, 1)) * 2**32) / 2**32
    seed = int.from_bytes(sha256(label.encode()).digest()[:16], "big")
    n = int(np.random.default_rng(seed).binomial(SHOTS, p))
    return n, (max(0, n / SHOTS - DELTA), min(1, n / SHOTS + DELTA))


def outward(interval):
    return [floor(interval[0] * 1e6), ceil(interval[1] * 1e6)]


def enrolled_background():
    receipt = json.loads((rims.HERE / "closed-enrollment.json").read_text())
    assert receipt["manifest_sha256"] == rims.MANIFEST and N == 10
    edges = [
        (a, b)
        for a, b, *_ in receipt["oriented_gates_owner_peer_slots_rank_receipts_flux"]
    ]
    allowed = {frozenset(e) for e in edges}
    assert all(
        frozenset(e) in allowed
        for e in rims.loop(rims.TARGET) + rims.loop(rims.REFERENCE)
    )
    for a, b in product((1, 2, 3), repeat=2):
        s = swap_term(a, b)
        assert (s.left, s.right, s.flux, s.amplitude) == (b, a, 0, 1) and CHARGE_THIRDS[
            a
        ] == 1
    # Four weak lowers and two further colour singles neutralize the ring.
    # Root the charging tree at the peer of target station zero.
    parent = {rims.REFERENCE[0]: None, rims.TARGET[0]: rims.REFERENCE[0]}
    for path in (rims.REFERENCE, rims.TARGET):
        for a, b in zip(path, path[1:]):
            parent[b] = a
    load = dict(
        zip(
            rims.TARGET + rims.REFERENCE,
            [1] * N + [0, 1, 1, -3, -3, -3, -3, 0, 0, 0],
            strict=True,
        )
    )
    flow = {}
    for v in reversed(list(parent)):
        u = parent[v]
        if u is None:
            continue
        assert frozenset([v, u]) in allowed
        flow[(v, u)] = load[v]
        load[u] += load[v]
    assert load[rims.REFERENCE[0]] == 0
    return [[v, u, f] for (v, u), f in flow.items()]


def swap_site(site, bond):
    other = (bond + 1) % N
    return other if site == bond else bond if site == other else site


def shifted(sites, j):
    return tuple(sorted((v + j) % N for v in sites))


def word_matrix():
    words = list(combinations(range(N), 3))
    index = {w: i for i, w in enumerate(words)}
    swaps = np.array(
        [
            [index[tuple(sorted(swap_site(x, j) for x in w))] for w in words]
            for j in range(N)
        ]
    )
    twice = N * np.eye(len(words), dtype=int) - np.eye(len(words), dtype=int)[
        swaps
    ].sum(axis=0)
    return words, index, swaps, twice


def orbit_basis(words, index):
    visited = set()
    cols = []
    for w in words:
        if w in visited:
            continue
        col = np.zeros(len(words), dtype=int)
        for j in range(N):
            v = shifted(w, j)
            visited.add(v)
            col[index[v]] = (-1) ** j
        assert np.count_nonzero(col) == N
        cols.append(col)
    return np.column_stack(cols)


def breakup(shared):
    # Anchor the freely separated third colour change at station zero in
    # co-moving coordinates. A one-step translation of it has character -1.
    pairs = list(permutations(range(N), 2) if shared else product(range(N), repeat=2))
    index = {w: i for i, w in enumerate(pairs)}
    twice = 2 * np.eye(len(pairs), dtype=int)
    for i, (a, b) in enumerate(pairs):
        for d in (-1, 1):
            twice[i, index[((a + d) % N, (b + d) % N)]] += 1
        if shared:
            for j in range(N):
                twice[i, i] += 1
                twice[i, index[(swap_site(a, j), swap_site(b, j))]] -= 1
        else:
            twice[i, i] += 4
            for d in (-1, 1):
                twice[i, index[((a + d) % N, b)]] -= 1
                twice[i, index[(a, (b + d) % N)]] -= 1
    assert np.array_equal(twice, twice.T)
    # On the pair + single channel E=1 is possible. Remove that endpoint
    # before counting real roots; report its multiplicity separately.
    p = sp.Matrix(twice.tolist()).charpoly().as_poly()
    x = p.gens[0]
    q = sp.Poly(x - 2, x)
    mult = 0
    while p.eval(2) == 0:
        p = p.exquo(q)
        mult += 1
    below = sum(factor.count_roots(-sp.oo, 2) * m for factor, m in p.factor_list()[1])
    assert below == 0 and (mult == 1 if shared else mult == 0)
    return {"dimension": len(pairs), "below_one": int(below), "at_one": mult}


def certify(twice, compact):
    m = sp.Matrix(twice.tolist())
    p = m.charpoly().as_poly()
    minor = m.minor_submatrix(compact, compact).charpoly(p.gens[0]).as_poly()
    lo, hi = sp.Rational(1334, 1000), sp.Rational(1335, 1000)
    assert p.count_roots(-sp.oo, lo) == 0 and p.count_roots(lo, hi) == 1
    assert p.eval(2) == 0
    q = p
    while q.eval(2) == 0:
        q = q.exquo(sp.Poly(p.gens[0] - 2, p.gens[0]))
    assert q.count_roots(-sp.oo, 2) == 1
    # Diagonal spectral projector equals the corresponding minor divided by
    # the derivative of the characteristic polynomial at a simple eigenvalue.
    derivative = p.diff()
    assert derivative.count_roots(lo, hi) == 0
    sign = sp.sign(derivative.eval(lo))
    for bound, direction in [(sp.Rational(79, 100), 1), (sp.Rational(80, 100), -1)]:
        poly = (minor - bound * derivative) * sign * direction
        assert poly.count_roots(lo, hi) == 0 and poly.eval(lo) > 0
    return {
        "lowest_energy_millionths": [667000, 667500],
        "next_energy": 1,
        "compact_probability_percent_bounds": [79, 80],
        "twice_energy_polynomial": list(map(int, p.all_coeffs())),
    }


def cyclic_state(words, index, shape):
    v = np.zeros(len(words))
    for j in range(N):
        v[index[shifted(shape, j)]] = (-1) ** j / sqrt(N)
    return v


def weigh_single_line(words, index, swaps, twice):
    """Compare work on one momentum-resolved mode with the same polarized fill."""
    returned = {}
    for winding in (0, 4, 5, 6):
        visited = set()
        cols = []
        for w in words:
            if w in visited:
                continue
            v = np.zeros(len(words), complex)
            for j in range(N):
                z = shifted(w, j)
                visited.add(z)
                v[index[z]] = np.exp(2j * pi * winding * j / N) / sqrt(N)
            cols.append(v)
        basis = np.column_stack(cols)
        e, modes = eigh(basis.conj().T @ twice @ basis / 2)
        # Inputs to this additional comparison include an ideal *lowest-line*
        # selector per translation setting. No line energy enters the work read.
        assert e[1] - e[0] > 0.02
        state = basis @ modes[:, 0]
        banks = [
            read(
                f"single-line/{winding}/bond/{j}",
                np.linalg.norm(state - state[perm]) ** 2 / 4,
            )
            for j, perm in enumerate(swaps)
        ]
        work = np.sum([band for _, band in banks], axis=0)
        # Excess-oriented-colour current across bond 0: +/-1/2 on unequal
        # marked/blue occupations and zero elsewhere. Other exchanges leave
        # the local number of colour changes intact.
        here = np.array([int(0 in w) for w in words], float)
        swap = np.eye(len(words))[swaps[0]]
        hand = 0.5j * (np.diag(here) @ swap - swap @ np.diag(here))
        ev, vec = eigh(hand)
        pop = abs(vec.conj().T @ state) ** 2
        positive = read(f"single-line/{winding}/current+", sum(pop[ev > 0.25]))
        negative = read(f"single-line/{winding}/current-", sum(pop[ev < -0.25]))
        signed = 0.5 * (np.array(positive[1]) - np.array(negative[1])[::-1])
        returned[str(winding)] = {
            "odd_work_counts": [n for n, _ in banks],
            "work_millionths": outward(work),
            "current_plus_minus_banks": [positive[0], negative[0]],
            "current_millionths": outward(signed),
        }
    # The polarized blank is swap-even at every bond. Nonnegativity of the
    # joint Hamiltonian fixes it as a ground state (degeneracy is allowed).
    returned["polarized_blank_odd_counts"] = [
        read(f"all-blue/{j}", 0)[0] for j in range(N)
    ]
    assert returned["5"]["work_millionths"][0] > max(
        returned[k]["work_millionths"][1] for k in ("4", "6")
    )
    assert (
        returned["5"]["current_millionths"][0]
        <= 0
        <= returned["5"]["current_millionths"][1]
    )
    assert (
        returned["4"]["current_millionths"][0] * returned["6"]["current_millionths"][1]
        < 0
        or returned["4"]["current_millionths"][1]
        * returned["6"]["current_millionths"][0]
        < 0
    )
    return returned


def separation_work():
    """Measure total contact work by sampling a uniformly selected native bond."""
    pairs = list(permutations(range(N), 2))
    index = {w: i for i, w in enumerate(pairs)}
    data = {}
    for separation in (1, 2, 3, 4):
        for parity in (-1, 1):
            probe = np.zeros(len(pairs))
            probe[index[(0, separation)]] = 1 / sqrt(2)
            probe[index[(separation, 0)]] = parity / sqrt(2)
            expected = 0.0
            for j in range(N):
                perm = [index[tuple(swap_site(x, j) for x in w)] for w in pairs]
                expected += np.linalg.norm(probe - probe[perm]) ** 2 / 4
            count, band = read(f"pinned/{separation}/{parity}", expected / N)
            data[f"separation_{separation}_parity_{parity}"] = {
                "odd_counts": count,
                "work_millionths": outward(N * np.asarray(band)),
            }
    return data


def identify_colours():
    # Compare the two alternatives of a local Ramsey probe at equal load.
    # A split-stock reference tests the same plate on an occupied vs an
    # empty path. The recombiner reverses the preparatory dressed split.
    omega = np.exp(2j * pi / 3)
    centre = np.array([omega, omega, omega])
    diagonal = np.array([omega, omega.conjugate(), 1.0])
    output = {}
    for name, phases in [("colour_centre", centre), ("noncentral_turn", diagonal)]:
        for label, i in [("red_blue", 0), ("green_blue", 1)]:
            probability = abs((phases[i] + phases[2]) / 2) ** 2
            n, band = read(name + label, probability)
            output[name + "_" + label] = {
                "returns": n,
                "interval_millionths": outward(band),
            }
    n, band = read("split_stock_centre", abs((1 + omega) / 2) ** 2)
    output["occupied_vs_empty_arm"] = {
        "returns": n,
        "interval_millionths": outward(band),
    }
    # A transfer of the blue reference to the neighbouring upper has a signed
    # flux response. Recolouring an occupied site gives the same cut charge.
    term = swap_term(3, 4)
    assert CHARGE_THIRDS[4] == 0 and term.flux == -1
    output["colour_replacement_excess_thirds"] = [
        CHARGE_THIRDS[c] - CHARGE_THIRDS[3] for c in (1, 2)
    ]
    output["swap_to_upper_endpoint_flux_thirds"] = term.flux
    return output


def translation_selector(words, index, state, label):
    # Ten coherent powers of the physical cyclic permutation followed by
    # the ten-port Fourier readout. Every native colour swap has zero flux write.
    phases = np.exp(-2j * pi * np.arange(N) / N)
    projected = 0j * np.zeros((N, len(words)))
    for j in range(N):
        moved = np.empty_like(state)
        for i, w in enumerate(words):
            moved[index[shifted(w, j)]] = state[i]
        projected += phases[:, None] ** j * moved / N
    probability = np.linalg.norm(projected[5]) ** 2
    return read(label, probability)[0]


def result():
    flow = enrolled_background()
    words, index, swaps, twice = word_matrix()
    u = orbit_basis(words, index)
    projected = u.T @ twice @ u
    assert not np.any(projected % N)
    compact = index[(0, 1, 2)]
    col = int(np.flatnonzero(u[compact])[0])
    proof = certify(projected // N, col)
    # Three compact shapes with an explicitly selected relative phase. The
    # lone green is symmetric among the three changes; the other two are red.
    a = cyclic_state(words, index, (0, 1, 2))
    r = (
        cyclic_state(words, index, (0, 1, 3)) - cyclic_state(words, index, (0, 2, 3))
    ) / sqrt(2)
    assert np.linalg.norm((a - twice @ a / 2) - r / sqrt(2)) < 1e-12
    src = (3 * a + r) / sqrt(10)
    reverse = (3 * a - r) / sqrt(10)
    contiguous = abs(a) > 0
    e, modes = eigh(projected / (2 * N))
    vectors = (u / sqrt(N)) @ modes
    records = {}
    for label, state in [("compact_plus", src), ("phase_reversed", reverse)]:
        banks = [
            read(f"{label}/work/{j}", np.sum(abs(state - state[perm]) ** 2) / 4)
            for j, perm in enumerate(swaps)
        ]
        work = np.sum([interval for _, interval in banks], axis=0)
        records[label] = {
            "accepted_at_translation_bin_five": translation_selector(
                words, index, state, label + "/translation"
            ),
            "odd_exchange_counts": [n for n, _ in banks],
            "work_millionths": outward(work),
        }
        if label == "compact_plus":
            weight = (1 - work[1]) / (1 - proof["lowest_energy_millionths"][0] / 1e6)
            persistence = max(0, sqrt(weight * 0.79) - sqrt((1 - weight) * 0.21)) ** 2
            records[label]["certified_min_weight_millionths"] = floor(weight * 1e6)
            records[label]["all_waits_contiguous_min_millionths"] = floor(
                persistence * 1e6
            )
            assert persistence > 0.32
        for ticks in (0, 1, 3):
            after = vectors @ (np.exp(-1j * pi / 2 * ticks * e) * (vectors.T @ state))
            n, interval = read(
                f"{label}/position/{ticks}", np.sum(abs(after[contiguous]) ** 2)
            )
            records[label][f"contiguous_at_{ticks}_pulses"] = {
                "hits": n,
                "interval_millionths": outward(interval),
            }
    # Calibrate the duration with a separate colour pair, initially different.
    # Only the first rising half-transfer branch is selected by the apparatus.
    n, time_read = read("clock/single_half", 0.5)
    duration = 2 * np.arcsin(np.sqrt(time_read))
    # Duhamel bound for any probability derivative <= spectral width on this
    # prepared momentum sector. The clock calibration alone sets the wait range.
    for label, state in [("compact_plus", src), ("phase_reversed", reverse)]:
        times = 3 * duration
        middle = np.mean(times)
        after = vectors @ (np.exp(-1j * middle * e) * (vectors.T @ state))
        p = np.sum(abs(after[contiguous]) ** 2)
        err = (e[-1] - e[0]) * (times[1] - times[0]) / 2
        forecast = outward([max(0, p - err), min(1, p + err)])
        held = records[label]["contiguous_at_3_pulses"]["interval_millionths"]
        assert max(held[0], forecast[0]) <= min(held[1], forecast[1])
        records[label]["forecast_three_pulses_millionths"] = forecast
    # Same locations, same colour populations. Exchange of neighbouring
    # tagged colours distinguishes relative phases of the three green positions.
    control = {}
    for label, phases in [
        ("symmetric", np.ones(3)),
        ("rephased", np.exp(2j * pi * np.arange(3) / 3)),
    ]:
        control[label] = [
            read(f"internal/{label}/{j}", abs(phases[j] - phases[j + 1]) ** 2 / 6)[0]
            for j in (0, 1)
        ]
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": rims.MANIFEST,
        "observer_ring": rims.TARGET,
        "external_reference_tree_integer_flux": flow,
        "copies_per_independent_bank": SHOTS,
        "duration_half_transfer_counts": n,
        "half_transfer_action_millionths": outward(duration),
        "two_plus_one": breakup(True),
        "three_free": breakup(False),
        "trimer_in_symmetric_colour_sector": proof,
        "work_and_position": records,
        "constituent_readers": identify_colours(),
        "pinned_separation_work": separation_work(),
        "sharp_three_neighbours_translation_bin_five": translation_selector(
            words, index, np.eye(len(words))[compact], "sharp/translation"
        ),
        "line_against_polarized_ground": weigh_single_line(words, index, swaps, twice),
        "internal_exchange_controls": control,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    value = json.dumps(result(), indent=2) + "\n"
    if args.verify:
        if value != (HERE / "readings.json").read_text():
            raise SystemExit("Trimer readings differ.")
        print(
            "Verified exact breakup floors, local work, held position readings and all-wait persistence."
        )
    else:
        print(value, end="")
