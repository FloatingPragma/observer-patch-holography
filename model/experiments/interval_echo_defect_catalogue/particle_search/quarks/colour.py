"""Resolve colour multiplicities with sliding material readers on a written wall pair."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from math import exp
from pathlib import Path

import numpy as np

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.candidate_laws.interval_echo import candidate
from model.candidate_laws.interval_echo.openwave.quark_winding.written_junction import (
    polarization,
)


HERE = Path(__file__).resolve().parent


def check_instruments():
    """Use the integer form of the native 99-state operators, including off-code rows."""
    write = law._write_pattern()
    selector = np.repeat([int(abs(d) == 1) for _, d in law.LABELS], law.N_SRC)
    for reference_first in (False, True):
        columns = [law.SRC.index((1, n) if reference_first else (n, 1)) for n in (1, 2)]
        prepared = write[:, columns]
        np.testing.assert_array_equal(
            prepared.T @ (selector[:, None] * prepared), 2 * np.diag([0, 1])
        )
        np.testing.assert_array_equal(prepared.T @ prepared, 2 * np.eye(2, dtype=int))

    # On written memory the lower block of the echo is D/2. The generator is G2/2.
    dim = len(write)
    identity = np.eye(dim, dtype=int)
    dmat = 2 * identity - write @ write.T
    reflection, contrast = law._label_ops()
    couplings = (int(candidate.KAPPA), 0)
    assert couplings[0] == 8

    def word(head, pair):
        result = np.zeros(dim, dtype=int)
        for sign in (-1, 1):
            idx = law.LABELS.index((head, sign)) * law.N_SRC + law.SRC.index(pair)
            result[idx] = 1
        return result

    for kappa in couplings:
        g2 = identity + np.kron(
            2 * kappa * contrast - reflection, np.eye(law.N_SRC, dtype=int)
        )
        for head, a, b in product((0, 1), (1, 2), (1, 2)):
            v = word(head, (a, b))
            active = (a, b) == (1 + head, 2 - head)
            other = word(1 - head, (b, a))
            # Active block kappa*(I-SWAP)/2, blocked column kappa*I.
            eight_hv = 4 * kappa * (v - other) if active else 8 * kappa * v
            inner = g2 @ (dmat @ v)
            np.testing.assert_array_equal(dmat @ inner, eight_hv)
            np.testing.assert_array_equal(
                write.T @ inner, np.zeros(law.N_SRC, dtype=int)
            )


def backgrounds(loads, heads):
    return loads - np.diff(np.r_[0, heads, 0])


def possible_heads(loads, gauss):
    heads = np.cumsum(loads - gauss)
    if heads[-1] or np.any((heads < 0) | (heads > 1)):
        return None
    return heads[:-1]


def component_size(gauss, fixed_heads=None):
    fixed_heads = {} if fixed_heads is None else fixed_heads
    ways = [1, 0]
    for i, g in enumerate(gauss):
        ways = [
            sum(count for old, count in enumerate(ways) if g + new - old in (0, 1))
            if fixed_heads.get(i, new) == new
            else 0
            for new in (0, 1)
        ]
    return ways[0]


def windows(loads):
    return loads[:-2] + loads[1:-1] + loads[2:]


def ambiguous_pairs(gauss):
    # L=3m+1 and N=m+1 fix the residue-zero entries of any possible twin pair.
    length = len(gauss)
    assert length % 3 == 1 and sum(gauss) == length // 3 + 1
    index = np.arange(length)
    twins = []
    for site in range(0, length, 3):
        pair = [(index % 3 == residue).astype(int) for residue in (1, 2)]
        for loads in pair:
            loads[site] = 1
        if all(possible_heads(loads, gauss) is not None for loads in pair):
            np.testing.assert_array_equal(windows(pair[0]), windows(pair[1]))
            twins.append((site, pair))
    return twins


def local_pulse(loads, heads, edge):
    """Update the sharp word at pi/8 using the verified native contact columns."""
    a, b = loads[edge : edge + 2]
    if (a, b) != (heads[edge], 1 - heads[edge]):
        return False
    loads[edge : edge + 2] = [b, a]
    heads[edge] = 1 - heads[edge]
    return True


def check_small_paths():
    for length in (4, 7, 10):
        idx = np.arange(length)
        gauss = backgrounds((idx % 3 == 0).astype(int), (idx[:-1] % 3 == 0).astype(int))
        signatures = Counter()
        for word in product((0, 1), repeat=length):
            if possible_heads(np.array(word), gauss) is not None:
                signatures[tuple(windows(np.array(word)))] += 1
        assert sum(signatures.values()) == component_size(gauss)
        assert max(signatures.values()) <= 2
        assert list(signatures.values()).count(2) == len(ambiguous_pairs(gauss))


def read_bank(words, gauss, seed):
    rng = np.random.default_rng(seed)
    bank = {}
    for name, word in words.items():
        after = word.copy()
        local_pulse(after, possible_heads(word, gauss), edge=1)
        numerators = np.r_[windows(word), windows(after)[2]]
        counts = rng.binomial(256, numerators / 3)
        decoded = np.rint(3 * counts / 256).astype(int)
        disagreements = np.flatnonzero(decoded != numerators).tolist()
        assert not disagreements
        bank[name] = dict(
            counts_by_window_then_pulsed_window=counts.tolist(),
            errors=disagreements,
        )
    return bank


def run():
    check_instruments()
    check_small_paths()
    path, _, _ = polarization.layout()
    x = polarization.X
    initial = polarization.common_heads(path)
    direct = np.diff(path) > 0
    directed = np.where(direct, initial, 1 - initial)
    words = {}
    source_records = {}
    final_heads = {}
    for shift, name in [(1, "negative_left"), (-2, "positive_left")]:
        bulk, wall, current, _ = polarization.translated(path, shift)
        gauss = backgrounds(bulk, directed)
        heads = directed - current
        np.testing.assert_array_equal(possible_heads(wall, gauss), heads)
        words[name] = wall
        final_heads[name] = heads
        excess = windows(wall) - windows(bulk)
        support = np.flatnonzero(excess)
        source_records[name] = {
            "nonzero_window_excess_by_left_coordinate": {
                str(x[i]): int(excess[i]) for i in support
            },
            "endpoint_numerators_in_thirds": [
                int(excess[x[:-2] < 60].sum()),
                int(excess[x[:-2] >= 60].sum()),
            ],
        }
    assert np.isin(gauss, (0, 1)).all()
    (site_and_pair,) = ambiguous_pairs(gauss)
    site, twins = site_and_pair
    assert all(
        not any(np.array_equal(twin, w) for twin in twins) for w in words.values()
    )

    # Transport one whole excess from the far core to the near core, crossing each
    # intervening link once. Material and all written heads must return the direct result.
    dressed = words["negative_left"].copy()
    dressed_heads = final_heads["negative_left"].copy()
    crossed = []
    for source in range(1, 119, 3):
        start = int(np.flatnonzero(x == source)[0])
        for edge in (start - 1, start - 2, start - 3):
            assert local_pulse(dressed, dressed_heads, edge)
            crossed.append(edge)
    assert len(crossed) == len(set(crossed)) == 120
    np.testing.assert_array_equal(dressed, words["positive_left"])
    np.testing.assert_array_equal(dressed_heads, final_heads["positive_left"])

    twin_read = []
    for name, twin in zip(("first_twin", "second_twin"), twins, strict=True):
        words[name] = twin
        after = twin.copy()
        assert local_pulse(after, possible_heads(twin, gauss), edge=1)
        twin_read.append(int(windows(after)[2]))
    before = [int(windows(t)[2]) for t in twins]
    assert before == [1, 1] and twin_read == [2, 0]
    twin_distance = int(np.count_nonzero(twins[0] != twins[1]))
    assert twin_distance > 4
    total = component_size(gauss)
    seeds = [481313, 751313]
    schedules = 2 * len(words) * (len(path) - 1)
    return dict(
        source="313-port addressed written string; 105 binary excesses, fixed boundary heads and local Gauss background",
        port_list_sha256=sha256(json.dumps(path).encode()).hexdigest(),
        number_of_windows=len(path) - 2,
        component_size=total,
        signature_multiplicities={"one": total - 2, "two": 1},
        twin_shared_residue_zero_index=site,
        twin_hamming_distance=twin_distance,
        native_pulse_ports=path[1:3],
        witness_receiver_ports=path[2:5],
        twin_read_numerators=dict(
            before=before, native_pulse=twin_read, exchange_only=before
        ),
        direct_endpoints=source_records,
        whole_unit_route=dict(
            pulses=len(crossed),
            start_coordinate=118,
            end_coordinate=-2,
            changed_head_links=len(set(crossed)),
            final_material_and_heads_equal=True,
        ),
        counts=dict(
            trials_per_setting=256,
            seeds=seeds,
            settings_all_banks_and_sources=schedules,
            simultaneous_rounding_error_bound=2 * schedules * exp(-256 / 18),
            banks=[read_bank(words, gauss, seed) for seed in seeds],
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "results.json"
    if args.write:
        path.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    elif result != json.loads(path.read_text()):
        raise SystemExit("The calculated written-wall records differ from the receipt.")
    print(
        f"{result['component_size']} joint words, one unresolved pair before the pulse."
    )
