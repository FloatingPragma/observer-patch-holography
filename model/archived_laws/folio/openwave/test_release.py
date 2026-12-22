"""Checks on the paired, unsteered Folio releases."""

import gzip
import json

import numpy as np

from . import control, release


def test_delivered_receipts():
    report = release.run()
    assert report == json.loads(release.FILE.read_text())
    s = report["summary"]
    assert s["pairs"] == 256 and s["lifetime"] == 79348
    assert s["survival"]["12"] == 256 and s["survival"]["32"] == 240
    assert s["first"] == [76, 123, 57] and s["upper_first"] == [27, 56, 38]
    assert len(s["contacts"]) == 5 and s["contacts"][0] == 202612220042
    assert report["theory"]["mean_exit"] == 32
    assert report["theory"]["survival"]["12"] == 0.9877925677


def test_changed_target_and_visit_detector():
    report, example = control.run()
    assert report == json.loads(control.FILE.read_text())
    assert example == gzip.decompress(control.EXAMPLE.read_bytes())
    assert control.read_contact(json.loads(example)) == [0, 1, 2]
    assert report["second_wait"] == 519 and report["log10_upper"] <= -22908
    # A first delay can be counted even though the native first word never fails.
    words = [[14, -1, 3, 0, -1], [15, 3, 3, 1, 0]]
    counts = control.first_answers([{"names": [words]}])
    assert counts[0, False] == 1 and counts[0, True] == 0


def test_tab_modes_and_absorbing_control():
    board = release.federation(0)
    peers = release.law.contacts(board)
    n = len(peers)
    P = np.zeros((n, n))
    for i, row in enumerate(peers):
        P[i, row] = 1 / 12
    np.testing.assert_array_equal(P, P.T)
    for mode in range(12):
        theta = 2 * np.pi * mode / 12
        wave = np.exp(1j * theta * (np.arange(n) % 12))
        np.testing.assert_allclose(P @ wave, np.cos(theta / 2) ** 2 * wave, atol=1e-13)
    keep = np.arange(n) != release.TARGET
    spectrum = np.linalg.eigvalsh(P[np.ix_(keep, keep)])
    assert spectrum[0] >= -1 / 3 - 1e-12 and spectrum[-1] < 1


def test_alternate_priority():
    board = release.federation(0)
    for seed in (release.SEED, 202612220042):
        paths = []
        for like in (False, True):
            for reverse in (False, True):
                pages = release.law.settle(
                    board, release.opening(board, like), seed=seed, reverse=reverse
                )
                prefix, _ = release.path_and_clocks(board, pages, like)
                paths.append(prefix)
        assert paths[1:] == [paths[0]] * 3
