"""Audit the receiver without giving it a simulator clock or the hidden shell."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ..hinge import law
from ..hinge.screen import Screen
from . import anticipate, interface_trial, journal, native_hand as hand


@pytest.mark.parametrize(
    "record",
    json.loads(Path(__file__).with_name("interface.json").read_text()),
    ids=lambda row: str(row["level"]),
)
def test_complete_delivery(record):
    if interface_trial.trial(record["level"]) != record:
        pytest.fail("Changed journal transmission or forecast")
    c = record["counts"]
    n = 20 * 4 ** record["level"]
    assert c["last_hand"] == n and c["last_wave_words"] == 9 * n
    assert c["unresolved"] + c["early"] + c["last"] == n * (n - 1)
    assert c["stalls"] and c["reversals"] and c["unadjusted_miss"]


def test_response_and_hand():
    motor = hand.motor
    checks = motor.check()
    assert checks["dimension"] == 12 and checks["turns"] == 60
    # The average pulse implements the modular turn with log density -i C
    # up to an additive scalar. Test an operator outside the commuting algebra.
    c = motor.D.mean(axis=0)
    h = -1j * c
    assert np.allclose(h, h.conj().T)
    rho = expm(h)
    values, basis = np.linalg.eigh(rho / rho.trace())
    assert min(values) > 0
    turn = (basis * values ** (1j * (motor.P - motor.phi))) @ basis.conj().T
    p = np.diag([0] * 12 + [1])
    rotated = turn.conj().T @ p @ turn
    assert np.max(abs(p - rotated)) > 0.01
    assert np.max(abs(rotated - hand.pulse().T @ p @ hand.pulse())) < 1e-12
    # A single gateway pulse and the free turn are indistinguishable on this hand.
    assert np.allclose(hand.pulse()[:, 12], hand.pulse(7, 1)[:, 12])
    assert not np.allclose(hand.pulse(), hand.pulse(7, 1))
    with pytest.raises(ValueError, match="gateway"):
        hand.read_page(1, 1, motor.phi)


def test_wrong_endpoint_and_conflicting_copy():
    s = Screen(0)
    _, chart = hand.ports(s)
    op = law.opening(s, 110)
    bad = op.copy()
    bad[0, 0] *= -1
    with pytest.raises(ValueError, match="Inconsistent"):
        hand.pages(s, chart, bad)
    words = journal.initial(s, chart, op)[0]
    receiver = journal.Receiver(0, chart[0], words)
    with pytest.raises(ValueError, match="Disagreement"):
        receiver.advance({0: (((3, 0, tuple(-v for v in words)),), ())})


def test_resume_with_another_chart_reference():
    s = Screen(0)
    op = law.opening(s, 14130468)
    books = journal.settle(s, op)
    # The prediction must be insensitive to which legal signing represents zero.
    refs = [
        anticipate.reference(s),
        law.settle(s, law.opening(s, 41), root=8)[0].tolist(),
    ]
    for h, book in enumerate(books):
        for ref in refs:
            for t in (1, len(book) - 1):
                reader = anticipate.Reader(s, ref, h)
                for page in book[:t]:
                    reader.append(page.arrivals)
                predicted = reader.predict()
                if t == 1:
                    with pytest.raises(ValueError, match="complete"):
                        reader.next_hand(book[0].dial, predicted)
                else:
                    assert predicted == {g: w for _, g, w in book[t].arrivals}
                    assert reader.next_hand(book[t - 1].dial, predicted) == book[t].dial
