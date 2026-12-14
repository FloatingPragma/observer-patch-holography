"""Run the clock and bearing controls in the row regression suite."""

from . import word_bearing, word_clock


def test_bearing():
    word_bearing.test_bearing_and_phase()


def test_word_replay():
    word_clock.test_replay_and_direction()


def test_word_clock():
    word_clock.test_independent_probe_and_reference()
