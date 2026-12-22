"""Compare coherent and mixed wall preparations with the same material counts."""

import argparse
from fractions import Fraction
from itertools import product
import json
from math import ceil

import numpy as np
from scipy.stats import beta

from model.candidate_laws.interval_echo.openwave.quark_winding.written_junction import (
    polarization,
)

from . import colour


def literal_wall(wall, heads, banks, name):
    """Check ideal uniqueness and the raw-count bound for one named contaminant."""
    residue = wall[np.arange(len(wall)) % 3 == 1]
    # A constant mean shift is nonnegative at an empty site and nonpositive at a full one.
    assert residue.min() == 0 and residue.max() == 1
    # Choose the first nonnegative allowed transfer from the deposited word.
    eligible = (wall[:-1] == heads) & (wall[1:] == 1 - heads)
    edge = int(np.flatnonzero(eligible & (polarization.X[:-1] >= 0))[0])
    moved = wall.copy()
    assert colour.local_pulse(moved, heads.copy(), edge)
    original, rival = colour.windows(wall), colour.windows(moved)
    settings = np.flatnonzero(original != rival)
    assert len(settings) == 2
    assert np.max(abs(original - rival)) == 1
    # Any admixture strictly below half passes the four-way nearest-value decision
    # at the population means, even though its raw probabilities differ.
    np.testing.assert_array_equal(np.rint((51 * original + 49 * rival) / 100), original)
    rows = []
    for i in settings:
        trials = banks["trials_per_setting"] * len(banks["banks"])
        clicks = sum(
            bank[name]["counts_by_window_then_pulsed_window"][i]
            for bank in banks["banks"]
        )
        alpha = 0.01 / 4  # one prespecified one-sided bound at each of four windows
        if rival[i] > original[i]:
            limit = (
                1
                if clicks == trials
                else beta.ppf(1 - alpha, clicks + 1, trials - clicks)
            )
            upper = 3 * limit - int(original[i])
        else:
            limit = 0 if clicks == 0 else beta.ppf(alpha, clicks, trials - clicks + 1)
            upper = int(original[i]) - 3 * limit
        rows.append(
            dict(
                left_coordinate=int(polarization.X[i]),
                clicks=int(clicks),
                trials=trials,
                sharp_numerator=int(original[i]),
                rival_numerator=int(rival[i]),
                admixture_upper_bound=ceil(1e9 * max(0, min(1, upper))) / 1e9,
            )
        )
    return dict(
        residue_one_occupied=int(sum(residue)),
        residue_one_size=len(residue),
        chosen_hop_left_coordinate=int(polarization.X[edge]),
        only_changed_windows=rows,
        simultaneous_99_percent_admixture_upper=min(
            r["admixture_upper_bound"] for r in rows
        ),
    )


def matched_local_sources(wall, heads, edges):
    """The eight corners differ by three independent allowed transfers near one core."""
    corners = list(product((0, 1), repeat=3))
    words = []
    for bits in corners:
        loads, coins = wall.copy(), heads.copy()
        for edge, bit in zip(edges, bits, strict=True):
            if bit:
                assert colour.local_pulse(loads, coins, edge)
        words.append(loads)

    # At pi/16 the active contact is (I+iX)/sqrt(2) up to a common phase.
    # The unnormalized columns have Gaussian-integer entries of magnitude one.
    half = np.array([[1, 1j], [1j, 1]])
    prepare = np.kron(np.kron(half, half), half)
    np.testing.assert_array_equal(prepare.conj().T @ prepare, 8 * np.eye(8))
    labels = [i for i, corner in enumerate(corners) if sum(corner) % 2 == 0]
    code = prepare[:, labels]
    readings = np.stack([colour.windows(word) for word in words])
    for setting in readings.T:
        np.testing.assert_array_equal(
            code.conj().T @ (setting[:, None] * code), sum(setting) * np.eye(4)
        )

    # A second half pulse on each edge converts each input into a definite sharp word.
    decoded = abs(prepare @ code) ** 2
    expected = 64 * np.eye(8)[:, [7 - i for i in labels]]
    np.testing.assert_array_equal(decoded, expected)
    np.testing.assert_array_equal(abs(code) ** 2, np.ones((8, 4)))
    # A calibrated local contrast click reads each left port on the same launch.
    tags = [tuple(map(int, word[edges])) for word in words]
    assert len(set(tags)) == 8
    predictions = []
    for label in labels:
        target = 7 - label
        selected = [j for j, tag in enumerate(tags) if tag == tags[target]]
        coherent_counts = abs(prepare[:, label]) ** 2
        dephased_counts = np.diag(coherent_counts)
        after_dephasing = prepare @ dephased_counts @ prepare.conj().T
        after_coherent = abs(prepare @ prepare[:, label]) ** 2
        before = Fraction(int(sum(coherent_counts[selected])), 8)
        mixture = Fraction(int(after_dephasing.diagonal().real[selected].sum()), 64)
        recohered = Fraction(int(after_coherent[selected].sum()), 64)
        predictions.append((before, mixture, recohered))
    (prediction,) = set(predictions)
    before, mixture, recohered = map(str, prediction)
    assert (before, mixture, recohered) == ("1/8", "1/8", "1")
    # Transfers stay within the aperture and leave both endpoint totals invariant.
    bulk = (polarization.X % 3 == 0).astype(int)
    left = polarization.X[:-2] < 60
    excess = readings - colour.windows(bulk)
    endpoint_pairs = {(int(row[left].sum()), int(row[~left].sum())) for row in excess}
    (endpoints,) = endpoint_pairs
    return dict(
        pulse_left_coordinates=polarization.X[edges].tolist(),
        common_endpoint_numerators_in_thirds=list(endpoints),
        equal_compressed_window_effects=readings.shape[1],
        dimension_of_matched_subspace=code.shape[1],
        decoded_left_port_bits={
            "".join(map(str, corners[i])): list(tags[7 - i]) for i in labels
        },
        all_three_match_probability=dict(
            before_half_pulses={"coherent": before, "dephased": before},
            after_half_pulses={"coherent": recohered, "dephased": mixture},
            exchange_only_on_identical_inputs={"coherent": before, "dephased": before},
        ),
    )


def active_word_count(gauss, edge):
    # Both local head values are legal when the neighbouring heads have these values.
    fixed = {edge - 1: int(gauss[edge]), edge + 1: 1 - int(gauss[edge + 1])}
    return colour.component_size(gauss, fixed)


def check_small_ramsey():
    for length in (4, 7, 10):
        indices = np.arange(length)
        bulk = (indices % 3 == 0).astype(int)
        gauss = colour.backgrounds(bulk, bulk[:-1])
        legal = []
        for loads in product((0, 1), repeat=length):
            heads = colour.possible_heads(loads, gauss)
            if heads is not None:
                legal.append((np.array(loads), heads))
        by_word = {tuple(n): i for i, (n, _) in enumerate(legal)}
        alternating = np.array([(-1) ** int(h.sum()) for _, h in legal])
        for edge in range(1, length - 2):
            pulse = np.zeros((len(legal), len(legal)), dtype=int)
            for i, (loads, heads) in enumerate(legal):
                after = loads.copy()
                moved = colour.local_pulse(after, heads.copy(), edge)
                pulse[by_word[tuple(after)], i] = 1 if moved else -1
            np.testing.assert_array_equal(pulse @ alternating, -alternating)
            np.testing.assert_array_equal(pulse @ pulse, np.eye(len(legal)))
            assert np.trace(pulse) == active_word_count(gauss, edge) - len(legal)


def run():
    colour.check_instruments()
    check_small_ramsey()
    path, _, _ = polarization.layout()
    directed = np.where(
        np.diff(path) > 0,
        polarization.common_heads(path),
        1 - polarization.common_heads(path),
    )
    x = polarization.X
    cases = {}
    literal = {}
    banks = json.loads((colour.HERE / "results.json").read_text())["counts"]
    for shift, name, coordinates in [
        (1, "negative_left", [-6, 0, 6]),
        (-2, "positive_left", [-6, 1, 7]),
    ]:
        bulk, wall, current, _ = polarization.translated(path, shift)
        gauss = colour.backgrounds(bulk, directed)
        edges = [int(np.flatnonzero(x == coordinate)[0]) for coordinate in coordinates]
        cases[name] = matched_local_sources(wall, directed - current, edges)
        literal[name] = literal_wall(wall, directed - current, banks, name)
    edge = int(np.flatnonzero(x == 0)[0])
    total = colour.component_size(gauss)
    active = active_word_count(gauss, edge)
    bright = Fraction(active, 2 * total)
    return dict(
        literal_sharp_fingerprints=literal,
        local_wall_preparations=cases,
        full_path=dict(
            dimension=total,
            edge_ports=path[edge : edge + 2],
            edge_left_coordinate=int(x[edge]),
            allowed_words_at_this_edge=active,
            controlled_contact_against_idle=dict(
                exposure="pi/8",
                alternating_word_bright="0",
                uniformly_mixed_bright=str(bright),
                uniformly_mixed_bright_decimal=float(bright),
                changed_law_exchange_only_bright=["1", "1"],
            ),
            sharp_source_squared_overlap_with_alternating_word=str(Fraction(1, total)),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    output = colour.HERE / "coherence.json"
    if args.write:
        output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(output.read_text()):
        raise SystemExit("The calculated coherence controls differ from the receipt.")
    print(
        "Two four-dimensional window comparisons and one full-path Ramsey comparison verified."
    )
