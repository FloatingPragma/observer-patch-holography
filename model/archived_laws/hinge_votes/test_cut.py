"""Cross-check the cut without giving the reader any inner tags or tick settings."""

import json
from pathlib import Path

import pytest

from ..hinge import law
from ..hinge.screen import Screen
from . import cut, journal
from .anticipate import opposite


@pytest.mark.parametrize(
    "record",
    json.loads(Path(__file__).with_name("cut.json").read_text()),
    ids=lambda row: str(row["level"]),
)
def test_survey(record):
    if cut.trial(record["level"]) != record:
        pytest.fail("Changed hand, clock prediction or source response")
    assert record["mismatch"] != 0
    assert record["source"]["marked"]["later_wave_homes"] == 20 * 4 ** record["level"]


def test_same_first_words_and_endpoint_dials():
    s = Screen(0)
    op = law.opening(s, 14170920)
    stopped = cut.release(s, op, False)
    driven = cut.release(s, opposite(s, op, 6), lambda h, i: i <= 4)
    a, b = stopped[0], driven[0]
    assert a[0] == b[0]
    first, second = map(cut.reports, (stopped, driven))
    read = cut.readout(s.n_homes)
    for end, expected in [(2, (1, -1)), (4, (1, 1))]:
        assert a[end].dial == b[end].dial
        new = {g for p in a[1 : end + 1] for _, g, _ in p.arrivals}
        edges = cut.cut(s, new)
        signs = tuple(cut.comparison(edges, words) for words in (first, second))
        assert signs == expected
        delta = read[a[end].dial] - read[a[0].dial]
        assert [cut.residue(delta, len(new), len(edges), bit) for bit in signs] == [
            0,
            end % 4,
        ]
    # Even all twenty compressed terminal comparisons miss a common
    # four-turn change. The sign reports themselves distinguish the runs.
    assert first != second
    for books in (stopped, driven):
        assert {
            cut.finish(read, r, b[-1].dial)
            for r, b in zip(cut.reports(books), books, strict=True)
        } == {4}


def test_inconsistent_boundary():
    for k, b in ((1, 1), (8, 1), (2, 0)):
        with pytest.raises(ValueError, match="Invalid cut"):
            cut.residue(0, 2, k, b)
