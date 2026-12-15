"""Replay the two-clock herald on every route without a path approximation."""

import json
from itertools import permutations, product

import numpy as np

from . import prompt_pair as p

N = p.NAMES


def test_contact_records_and_sweep_closure():
    change = p.g.directions()
    rho = change.copy()
    for now in range(5, 9):
        assert not np.diagonal(rho, axis1=1, axis2=2).any()
        for edge in p.LAYERS[now % 4]:
            i, j = map(N.index, edge)
            assert not rho[:, i, j].any()
            swap = np.eye(7)
            swap[[i, j]] = swap[[j, i]]
            turn = (np.eye(7) + 1j * swap) / (1 + 1j)
            rho = turn @ rho @ turn.conj().T
    np.testing.assert_array_equal(rho, change)


def test_all_first_hits_and_returns():
    data = json.loads(p.OUT.read_text())
    assert data == p.receipt() and len(data["trips"]) == 168
    # Positions of marks 2 and 3. The non-emission sector never passes a tag test.
    words = list(permutations(N, 2))
    shifts = {}
    for layer in p.LAYERS:
        for u, v in layer:
            swapped = {u: v, v: u}
            shifts[u + v] = [
                words.index((swapped.get(i, i), swapped.get(j, j))) for i, j in words
            ]

    def first(now, end, target, amplitude):
        mask = np.array([j == target for _, j in words])
        for t in range(now, end):
            assert not amplitude[mask].any()
            for link in p.LAYERS[t % 4]:
                amplitude = (amplitude + 1j * amplitude[shifts[link]]) / (1 + 1j)
        return amplitude * mask[:, None]

    for key, (hit, back, a, b) in data["trips"].items():
        sender, start, _, relay = key
        launch = np.array([np.eye(7)[N.index(i)] * (j == sender) for i, j in words])
        emission = launch.T @ launch
        seen = first(int(start), hit, relay, launch)
        returned = first(hit, back, sender, seen)
        for block, exponent in ((seen, a), (returned, b)):
            np.testing.assert_array_equal(
                block.conj().T @ block, emission / 2**exponent
            )


def test_two_write_prediction_and_unprobed_sign_reports():
    rates = p.phase_rates()
    assert rates == {
        "quiet": [4, 0, 0],
        "-i": [7, -4, 0],
        "+i": [3, 0, -4],
        "-1": [6, -4, -4],
    }
    signs = np.array(list(product((-1, 1), repeat=7)))
    unanimous = (signs[:, 1] == signs[:, 2]) & (signs[:, 2] == signs[:, 3])
    rho = np.concatenate([((np.eye(7) + 1) * 2)[None], 4 * p.g.directions()])
    for phase, expected in (("-i", [10, -4, 0]), ("-1", [10, -4, -4])):
        u = (
            np.einsum("si,kij,sj->k", signs[unanimous], rho, signs[unanimous]).real
            / 128
        )
        np.testing.assert_array_equal(u, expected)
        np.testing.assert_array_equal(
            u, np.array(rates[phase]) + [10 - rates[phase][0], 0, 0]
        )
        for e in p.LAYERS[1]:
            i, j = map(N.index, e)
            swap = np.eye(7)
            swap[[i, j]] = swap[[j, i]]
            turn = (np.eye(7) + 1j * swap) / (1 + 1j)
            rho = turn @ rho @ turn.conj().T


def test_counts_from_every_start_and_maximum_doubling():
    # Number of holders at successive graph distances, by the three kinds of centre.
    for start in range(5, 9):
        for holder in N:
            sizes = (
                (2, 4)
                if holder == "C"
                else (3, 1, 2)
                if holder in "BD"
                else (1, 2, 1, 2)
            )
            counts = {}
            for m in (1, 2, 3, 4, 6, 8):
                counts[m] = p.count(holder, start, m)
                assert counts[m] == 4 * m - 1 + 4 * sum(
                    n * max(0, m - d) for d, n in enumerate(sizes, 1)
                )
            for m in (1, 2, 3, 4):
                assert 3 * counts[2 * m] <= 19 * counts[m]
            assert (3 * counts[2] == 19 * counts[1]) == (holder in "BD")
