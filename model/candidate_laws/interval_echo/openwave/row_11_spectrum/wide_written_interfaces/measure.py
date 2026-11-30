"""Test native written level-202 contacts with conserved load and independent receivers."""

import argparse
from collections import deque
from fractions import Fraction
from hashlib import sha256
from inspect import getfile
from itertools import product
import json
from math import factorial, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from strict_history.wide_replay import SCHEME, WideReplay

from model.candidate_laws.interval_echo import candidate
from model.candidate_laws.interval_echo.openwave.photon_identity.native_emission.measure import (
    four_h,
)
from model.candidate_laws.interval_echo.openwave.row_11_spectrum.wide_vacancy.measure import (
    enrollments,
)


HERE = Path(__file__).resolve().parent
LEVEL = 202
SEED = 20261126
DIGITS = (110, 155)
KAPPA = int(candidate.KAPPA)
LAW = candidate.native_law
TIMES = (0, 1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8, 16, 32)
SHOTS = 2**24
SAMPLING_SEEDS = (20262031, 20262079)
LSS_ADDRESS = 56601947985446557142046047589214066294664252941931586740751162929564500292164119447400570899889168912278343529357548623758


def meter_column(loads, signs, coin_parity=1):
    vector = np.zeros(LAW.DIM, dtype=int)
    for sign, amplitude in signs:
        for coin in (0, 1):
            memory_index = 1 + LAW.LABELS.index((coin, 2 * sign))
            vector[memory_index * LAW.N_SRC + LAW.SRC.index(loads)] = amplitude * (
                coin_parity if coin else 1
            )
    return vector


def native_certificate(kappa):
    h4 = four_h(kappa)
    parity_energy = (4 * kappa, 4 * kappa + 1)
    for loads in LAW.SRC:
        for parity, energy in zip((1, -1), parity_energy, strict=True):
            for coin_parity in (1, -1):
                eigenvector = meter_column(loads, [(1, 1), (-1, parity)], coin_parity)
                filled_even = loads == (1, 1) and coin_parity == 1
                np.testing.assert_array_equal(
                    h4 @ eigenvector, (0 if filled_even else 4 * energy) * eigenvector
                )
        quiet = np.zeros(LAW.DIM, dtype=int)
        for coin in (0, 1):
            ix = 1 + LAW.LABELS.index((coin, 0))
            quiet[ix * LAW.N_SRC + LAW.SRC.index(loads)] = 1
        np.testing.assert_array_equal(h4 @ quiet, 0)
    for sign in (1, -1):
        read = LAW.echo()[:, LAW.SRC.index((1 + sign, 1 - sign))]
        calibrated = meter_column((1, 1), [(sign, 1)]) / sqrt(2)
        np.testing.assert_array_equal(read, calibrated)
        for parity in (1, -1):
            analyzer = meter_column((1, 1), [(1, 1), (-1, parity)]) / 2
            assert abs(abs(analyzer @ read) ** 2 - 0.5) < 2e-16
    return {
        "written_parity_levels": list(parity_energy),
        "magnitude_two_parity_load_columns_checked": 36,
        "zero_contrast_spectator_columns_checked": 9,
        "direct_sharp_write_parity_probabilities": [0.5, 0.5],
        "odd_coin_energy_independent_of_endpoint_loads": True,
    }


def parity_decoder():
    # A quarter turn and relative phase decode the odd dimer energy into port 0.
    x = np.array([[0, 1], [1, 0]])
    roots = np.array([[1, 1], [1, -1]])
    quarter_turn = np.eye(2) + 1j * x
    decoder = quarter_turn @ np.diag([1, 1j])
    twice_amplitudes = decoder @ roots
    np.testing.assert_array_equal(
        twice_amplitudes.real**2 + twice_amplitudes.imag**2, 4 * x
    )
    return {
        "isolated_vacancy_dimer_energies": [KAPPA, KAPPA + 1],
        "odd_line_terminal_port": 0,
        "even_line_terminal_port": 1,
    }


def energy_bounds(written_costs):
    # One strict write per port. A written match replaces one active blank seam.
    write_choices = [(0, 0), *((1, cost) for cost in written_costs)]
    records = [(d, m, energy) for d in (5, 6) for m, energy in write_choices]
    endpoints = []
    for degree, written, energy in records:
        vacancy = KAPPA * (2 * degree - 6) + (energy - KAPPA) * written
        excess = KAPPA * (18 - 2 * degree) + (energy - KAPPA) * written
        endpoints.append((degree - written, vacancy, excess, written, energy))
    vacancy_rows = [(value, value + active) for active, value, _, _, _ in endpoints]
    neutral_rows = []
    for h, e in product(endpoints, repeat=2):
        active, potential = h[0] + e[0], h[1] + e[2]
        neutral_rows.extend(
            [
                (potential, potential + active),
                (potential + 2 * KAPPA, potential + 2 * KAPPA + active - 1),
            ]
        )
        if h[3] and e[3] and h[4] == e[4]:
            neutral_rows.append((potential - h[4], potential - h[4] + active))

    def enclosing(rows):
        return [min(lower for lower, _ in rows), max(upper for _, upper in rows)]

    one, neutral = enclosing(vacancy_rows), enclosing(neutral_rows)
    drop = one[1] - one[0]
    return {
        "one_vacancy_local_cases": len(vacancy_rows),
        "one_neutral_pair_local_cases": len(neutral_rows),
        "all_written_parities_vacancy_energies_enclosed": one,
        "all_written_parities_pair_energies_enclosed": neutral,
        "maximum_vacancy_energy_drop": drop,
        "maximum_ratio_above_matched_filled_reference": str(Fraction(one[1], one[0])),
        "minimum_missing_energy_for_one_pair": neutral[0] - drop,
        "minimum_missing_energy_for_two_independent_pairs": 2 * neutral[0] - drop,
    }


def label(port):
    owner, slot = divmod(port, 12)
    return [str(owner), slot]


class MatchedGeometry:
    """Compare the strict replay in two independently specified precisions."""

    def __init__(self):
        self.models = [WideReplay(LEVEL, digits=digits, seed=SEED) for digits in DIGITS]

    def history(self, owner):
        first, second = (model.history(owner) for model in self.models)
        assert first == second
        return first

    def links(self, station):
        first, second = (dict(model.links(station)) for model in self.models)
        assert first == second
        return first

    def external_writes(self, owner):
        record = self.history(owner)
        return sorted(
            (owner * 12 + p, peer * 12 + q)
            for p, peer, q in record.neighbors
            if record.partners[p] == 12
        )

    def write(self, a, b):
        first, second = self.links(a)[b], self.links(b)[a]
        assert first == second > 0
        a, b = sorted((a, b))
        a_cell, a_port = divmod(a, 12)
        b_cell, b_port = divmod(b, 12)
        sign = ((self.history(a_cell).mask >> a_port) & 1) - (
            (self.history(b_cell).mask >> b_port) & 1
        )
        assert sign in (-1, 1)
        return {
            "port_order": [label(a), label(b)],
            "write_tick": first,
            "written_contrast": 2 * sign,
        }

    def internal_path(self, a, b):
        assert a // 12 == b // 12
        past = {a}
        queue = deque([(a,)])
        while queue:
            path = queue.popleft()
            if path[-1] == b:
                return path
            for other, tick in sorted(self.links(path[-1]).items()):
                if other // 12 == a // 12 and not tick and other not in past:
                    past.add(other)
                    queue.append((*path, other))
        raise ValueError("No internal path around the strict written ports")

    def dimer(self, station):
        inside = sorted(
            other
            for other, tick in self.links(station).items()
            if other // 12 == station // 12 and not tick
        )
        return (station, inside[0])

    def apparatus(self, owner):
        (a, x), (b, y), *_ = self.external_writes(owner)
        assert len({owner, x // 12, y // 12}) == 3
        middle = self.internal_path(a, b)
        stations = [self.dimer(x), middle, self.dimer(y)]
        checked = set()
        for path in stations:
            # Silence any path chords as well as the exterior contacts.
            for p, q in zip(path, path[1:]):
                assert self.links(p)[q] == self.links(q)[p] == 0
            for p in path:
                row = self.links(p)
                assert len(row) in (5, 6)
                for q, tick in row.items():
                    assert self.links(q)[p] == tick
                    checked.add(tuple(sorted((p, q))))
        return stations, [self.write(a, x), self.write(b, y)], len(checked)

    def first_two_writes(self, origin):
        """Enroll the first eligible owner in distance and address order."""
        seen = {origin}
        search = {origin}
        for radius in range(5):
            for owner in sorted(search):
                if len(self.external_writes(owner)) >= 2:
                    return owner, radius
            search = {
                peer
                for owner in search
                for _, peer, _ in self.history(owner).neighbors
                if peer not in seen
            }
            seen.update(search)
        raise ValueError("No two-write owner in the frozen five-ring enrollment")


def build(kappa, sizes, word, park_first=False):
    """Twice the Hamiltonian on one vacancy per distinct material window."""
    basis = list(product(*(range(n) for n in sizes)))
    index = {position: i for i, position in enumerate(basis)}
    h = np.zeros((len(basis), len(basis)), dtype=np.int64)
    for i, positions in enumerate(basis):
        for slot, (position, size) in enumerate(zip(positions, sizes, strict=True)):
            for neighbor in (position - 1, position + 1):
                if 0 <= neighbor < size:
                    destination = (*positions[:slot], neighbor, *positions[slot + 1 :])
                    h[index[destination], i] -= 1
                    h[i, i] += 2 * kappa + 1
        if not park_first and (positions[0] == 0 or positions[1] == 0):
            h[i, i] += 2 * (4 * kappa + word[0])
        if positions[1] == sizes[1] - 1 or positions[2] == 0:
            h[i, i] += 2 * (4 * kappa + word[1])
    np.testing.assert_array_equal(h, h.T)
    starts = [index[(int(far), 0, 0)] for far in (False, True)]
    detected = np.array([position[2] == 1 for position in basis])
    return h, starts, detected


def receiver_reads(wave, detected):
    far, near = wave[:, detected, :], wave[:, ~detected, :]
    return np.stack(
        [
            np.sum(abs(far) ** 2, axis=1),
            np.sum(abs((near - far) / sqrt(2)) ** 2, axis=1),
        ]
    )


def read_probabilities(h, starts, detected):
    energies, columns = np.linalg.eigh(h / 2)
    evolution = np.exp(-1j * np.outer(TIMES, energies))
    amp = np.einsum("te,pe,es->tps", evolution, columns, columns.T[:, starts])
    np.testing.assert_allclose(np.sum(abs(amp) ** 2, axis=1), 1, atol=3e-14, rtol=0)
    return receiver_reads(amp, detected)


def direct_reads(sizes, writes):
    """Read the explicitly coherent sign registers in the original contact basis."""
    h4 = four_h(KAPPA)
    n = tuple(sizes)
    words = list(product(*(range(size) for size in n), (-1, 1), (-1, 1)))
    index = {word: i for i, word in enumerate(words)}
    h = np.zeros((len(words), len(words)), dtype=int)
    interfaces = [((0, 0), (1, 0)), ((1, n[1] - 1), (2, 0))]
    for i, word in enumerate(words):
        for slot, size in enumerate(n):
            for edge in range(size - 1):
                a, b = int(word[slot] != edge), int(word[slot] != edge + 1)
                col = LAW.SRC.index((a, b))
                h[i, i] += h4[col, col]
                if a != b:
                    destination = list(word)
                    destination[slot] = edge + b
                    h[index[tuple(destination)], i] += h4[LAW.SRC.index((b, a)), col]
        for boundary, ((x, u), (y, v)) in enumerate(interfaces):
            loads = (int(word[x] != u), int(word[y] != v))
            initial = meter_column(loads, [(word[3 + boundary], 1)])
            next_col = h4 @ initial
            for sign in (-1, 1):
                final = meter_column(loads, [(sign, 1)])
                value, rest = divmod(int(final @ next_col), 2)
                assert rest == 0
                destination = list(word)
                destination[3 + boundary] = sign
                h[index[tuple(destination)], i] += value
    np.testing.assert_array_equal(h, h.T)
    signs = tuple(write["written_contrast"] // 2 for write in writes)
    starts = [index[(p, 0, 0, *signs)] for p in (0, 1)]
    evolved = np.stack([expm(-1j * t * h / 4)[:, starts] for t in TIMES])
    detected = np.array([word[2] == 1 for word in words])
    return receiver_reads(evolved, detected)


def probability_series(h, start, detected, order):
    exact_h = h.astype(object)
    powers = [np.eye(len(h), dtype=object)[:, start]]
    for _ in range(order):
        powers.append(exact_h @ powers[-1])
    result = []
    for degree in range(0, order + 1, 2):
        factor = (-1) ** (degree // 2)
        value = sum(
            Fraction(
                factor
                * (-1) ** i
                * int(powers[i][detected] @ powers[degree - i][detected]),
                2**degree * factorial(i) * factorial(degree - i),
            )
            for i in range(degree + 1)
        )
        result.append(value)
    return result


def run_arm(kappa, sizes, rngs, park_first=False, direct=None):
    probabilities = np.zeros((2, len(TIMES), 2))
    total_series = [Fraction(0)] * 9
    for word in product((0, 1), repeat=2):
        h, starts, detected = build(kappa, sizes, word, park_first)
        probabilities += read_probabilities(h, starts, detected) / 4
        a, b = (probability_series(h, start, detected, 16) for start in starts)
        total_series = [
            old + (new - alt) / 4
            for old, new, alt in zip(total_series, a, b, strict=True)
        ]
    if park_first:
        assert not any(total_series)
        np.testing.assert_allclose(
            probabilities[..., 0], probabilities[..., 1], rtol=0, atol=2e-13
        )
    if direct is not None:
        np.testing.assert_allclose(probabilities, direct, rtol=0, atol=3e-13)
    if np.any(probabilities < -1e-14) or np.any(probabilities > 1 + 1e-14):
        raise ArithmeticError("Receiver outcomes must give a normalized probability")
    probabilities = np.clip(probabilities, 0, 1).round(12)
    counts = np.stack([rng.binomial(SHOTS, probabilities) for rng in rngs])
    first = next(([2 * i, str(c)] for i, c in enumerate(total_series) if c), None)
    gap = abs(probabilities[..., 0] - probabilities[..., 1]).max(axis=1)
    return {
        "positions_per_window": list(sizes),
        "receiver_yes_probability_by_instrument_time_and_input": probabilities.tolist(),
        "receiver_yes_counts_by_station_instrument_time_and_input": counts.tolist(),
        "receiver_no_counts_by_station_instrument_time_and_input": (
            SHOTS - counts
        ).tolist(),
        "maximum_probability_difference_by_instrument": gap.round(12).tolist(),
        "first_nonzero_receiver_probability_difference_order_and_coefficient": first,
    }


def run():
    model = MatchedGeometry()
    rngs = [np.random.default_rng(seed) for seed in SAMPLING_SEEDS]
    cases = []
    local, distance = model.first_two_writes(LSS_ADDRESS)
    for owner in [*enrollments(), local]:
        windows, writes, contacts = model.apparatus(owner)
        sizes = tuple(map(len, windows))
        cases.append(
            {
                "middle_owner": str(owner),
                "window_addresses": [[label(p) for p in path] for path in windows],
                "written_interfaces": writes,
                "reciprocal_incident_contacts_checked": contacts,
                "native": run_arm(
                    KAPPA, sizes, rngs, direct=direct_reads(sizes, writes)
                ),
                "first_interface_parked": run_arm(KAPPA, sizes, rngs, park_first=True),
                "exchange_only": run_arm(0, sizes, rngs),
            }
        )
    bins = len(cases) * len(TIMES) * len(rngs) * 3 * 2 * 2
    return {
        "schema": "oph.interval_echo.wide_written_interfaces.v1",
        "level": LEVEL,
        "strict_replay_scheme": SCHEME,
        "strict_replay_seed": SEED,
        "geometry_digits": list(DIGITS),
        "source_sha256": {
            name: sha256(Path(getfile(obj)).read_bytes()).hexdigest()
            for name, obj in (
                ("native_law", LAW),
                ("candidate", candidate),
                ("strict_wide_replay", WideReplay),
                ("integer_contact_builder", four_h),
                ("enrollment", enrollments),
                ("experiment", run),
            )
        },
        "locally_verified_native_blocks": native_certificate(KAPPA),
        "locally_verified_exchange_only_blocks": native_certificate(0),
        "local_energy_analyzer_calibration": parity_decoder(),
        "unit_filled_host_energy_bounds": energy_bounds((32, 33)),
        "unit_filled_host_with_prepared_coin_odd_controls": energy_bounds((0, 32, 33)),
        "times": list(TIMES),
        "instruments": ["far_port_vacancy", "antisymmetric_dimer_energy"],
        "source_settings": ["near_vacancy", "far_vacancy"],
        "coherent_full_contact_receiver_audit_absolute_tolerance": 3e-13,
        "wide_slice_address_only_anchor": str(LSS_ADDRESS),
        "strict_route_middle_owner_distance_from_anchor": distance,
        "shots_per_receiver_setting": SHOTS,
        "sampling_seeds": list(SAMPLING_SEEDS),
        "simultaneous_99_percent_single_bin_radius": sqrt(
            log(2 * bins / 0.01) / (2 * SHOTS)
        ),
        "cases": cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, help="Write the observer counts to a fresh path"
    )
    args = parser.parse_args()
    result = run()
    if args.output:
        with args.output.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    elif result != json.loads((HERE / "results.json").read_bytes()):
        raise SystemExit("Written-interface replay differs")
    print(
        "Native level-202 benches. Largest calculated far-port probability difference:",
        max(
            case["native"]["maximum_probability_difference_by_instrument"][0]
            for case in result["cases"]
        ),
    )


if __name__ == "__main__":
    main()
