"""The guessed sign and the re-prepared readout have different optimal scores."""

from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import pytest

from ..janus import network
from . import menu, proof, transfer
from .exact import Q


def test_transfer_envelope_from_the_actual_switch():
    opening = transfer.opening()
    assert proof.probabilities(opening, 0) == [Q(1) / 12] * 12
    for d in network.ports:
        prepared = transfer.register(d)
        assert proof.probabilities(prepared, 0) == [1, 0]
        assert prepared.outlets[0].tag == (d, 1)


def test_one_and_two_hop_predictions_on_every_axis():
    # Build the stochastic matrix directly from the twelve sharp measurements.
    channel = []
    for p in network.ports:
        row = [Q()] * 12
        for q in network.ports:
            a, b = proof.probabilities(menu.sharp(q), p)
            row[q] += a / 12
            row[network.opp[q]] += b / 12
        channel.append(row)
    for p, q in product(network.ports, repeat=2):
        law = channel[p]
        for n in (1, 2):
            assert sum(law) == 1
            guess = sum(x * network.side(d, q) for d, x in enumerate(law))
            fresh = sum(x * menu.dot(d, q) for d, x in enumerate(law))
            assert guess == menu.H * menu.dot(p, q) / (6 * 3 ** (n - 1))
            assert fresh == menu.dot(p, q) / (3**n)
            if n == 1:
                law = [
                    sum(x * channel[d][k] for d, x in enumerate(law))
                    for k in network.ports
                ]


def test_no_schedule_or_earlier_page_shortcut():
    for repeat in (True, False):
        books = transfer.settle(174, repeat, 0)
        assert (
            books == transfer.settle(174, repeat, 1) == transfer.settle(174, repeat, 2)
        )
        transfer.replay(174, repeat, books)
        # Replacing a masked opening in a copy fails the full replay.
        bad = [list(b) for b in books]
        h = transfer.PATHS[0][0]
        bad[h][0] = bad[h][0]._replace(new=())
        with pytest.raises(ValueError):
            transfer.replay(174, repeat, bad)


@pytest.mark.parametrize("repeat", [False, True])
def test_conditional_scores(repeat):
    record = json.loads(
        Path(__file__).with_name("transfer.json").read_text(encoding="utf-8")
    )
    actual = transfer.block(repeat)
    assert record["blocks"][int(repeat)] == actual
    assert record["atlas"] == network.levels()[0][1].mesh[0]["native_sha256"]
    for i, (n, guessed, fresh, leaked) in enumerate(actual["hops"]):
        assert leaked == n and n > 0
        if repeat:
            assert guessed == fresh == n
        else:
            eps = sqrt(log(16 / 0.05) / (2 * n))
            assert abs(guessed / n - (1 + (1 + sqrt(5)) / (6 * 3**i)) / 2) < eps
            assert abs(fresh / n - (1 + 1 / 3 ** (i + 1)) / 2) < eps
