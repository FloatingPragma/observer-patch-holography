"""Physical integrity and short checks on all four issued histories. See verify for the full replay."""

from copy import deepcopy
import gzip
from itertools import islice
import json

import pytest

from .. import bell, signed_service as service
from . import actuator, counterexample, helper, verify
from .opening import opening


@pytest.fixture(scope="module")
def archive():
    return verify.load()


def test_meter_and_rival():
    result = actuator.certify()
    assert result["signed_margin_floor"] >= 0.003633885
    assert counterexample.compare(result["signed_margin_floor"])["perturbed"] == [-1, 1]


def test_physical_rejections():
    first = json.loads(gzip.decompress(verify.PATH.read_bytes()))["entries"][0]
    assert actuator.read(first) == (0, 1, 11, 1)
    for pos in (2, 3, 4, 5):
        damaged = deepcopy(first)
        if pos == 2:
            damaged[2][0] = (damaged[2][0] + 1) % 12
        elif pos == 3:
            damaged[3].reverse()
        elif pos == 4:
            damaged[4][1][0][0] += 1
        else:
            damaged[-1][0][1] *= -1
        with pytest.raises(ValueError):
            actuator.read(damaged)


def test_tape(archive):
    assert bell.extract(verify.PATH) == json.loads(bell.TAPE.read_text())


@pytest.mark.parametrize("seed", [321, 881])
@pytest.mark.parametrize("mode", ["signed", "control"])
def test_opening_and_first_block(archive, seed, mode):
    data, table = archive
    case = data[f"{seed}/{mode}"]
    assert case["prefix"] == 4061
    prefix = [table[ix] for ix in case["pages"][: 4061 + 694]]
    assert prefix[:4061] == list(opening(seed))
    hubs = []
    for h in (0, 1):
        journal = [q for q in prefix if h in q[:2]]
        hub = list(service.decode(verify.local_checks(journal)))
        assert len(hub) == 512
        hubs.append(hub)
    assert hubs[0] == hubs[1]
    assert verify.replay(service.block(0), hubs[0], seed, mode == "control") == (
        512,
        56,
    )
    assert [q for cmd, w in hubs[0] for q in verify.posts(cmd, w)] == prefix[4061:]
    side, copy = prefix[4207:4209]
    assert side[:3] == (5, 1, 1) and copy == (1, 0, 5, side[3])
    changed = hubs[0].copy()
    cmd, w = changed[146]
    changed[146] = (cmd, -w)
    with pytest.raises(ValueError, match="147"):
        verify.replay(
            islice(service.block(0), 147), changed[:147], seed, mode == "control"
        )


def test_suffix_ambiguity():
    with pytest.raises(ValueError):
        service.trailing_window(3)
    lookup = service.trailing_window(4)
    tail = ((0, 5), (0, 7), (0, 6))
    assert lookup[((1, 1),) + tail] == service.Request(2, 0, "Z")
    assert lookup[((0, 3),) + tail] == service.Request(5, 0, "Z")


def test_helper_prediction_on_all_conditions():
    helper.conditional()
