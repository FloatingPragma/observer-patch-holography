from copy import deepcopy
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("occupied_check", HERE / "check.py")
reader = module_from_spec(spec)
spec.loader.exec_module(reader)
records = json.loads((HERE / "records.json").read_bytes())["level202-r7904"]


def test_receipt():
    reader.verify()


def test_no_grid_or_reference_label():
    assert reader.solve([2]) is None
    assert reader.solve([2, 2]) is None
    assert reader.solve([Fraction(-2, 7), Fraction(4, 7)]) == (
        Fraction(-2, 7), {Fraction(2, 7), Fraction(-4, 7)})
    with pytest.raises(ValueError, match="more than two"):
        reader.solve([1, 2, 3])


def test_exchange_controls():
    with pytest.raises(ValueError, match="disputed copies"):
        reader.pulse([0, 3, 0, 0, 3, 0])
    with pytest.raises(ValueError, match="failed inverse"):
        reader.pulse([0, 3, 1, 0, -3, -1])


def test_same_event_can_fail():
    data = deepcopy(records)
    origin = next(r[4] for r in data["doubles"] if r[4] is not None)
    event = next(b for b in data["births"] if b[0] == origin)
    event[4:] = [0, 0] if event[4] else [-3, 3]
    with pytest.raises(ValueError, match="same-event prediction"):
        reader.analyze(data)


@pytest.mark.parametrize("value,reason", [(6, "prediction missed"), (3, "no distinct")])
def test_competing_colour(value, reason):
    data = deepcopy(records)
    for r in data["doubles"]:
        if r[6]-r[5] == 4:
            r[6], r[9] = r[5]+value, r[8]-value
    with pytest.raises(ValueError, match=reason):
        reader.analyze(data)


def test_listener_error_and_copy_controls():
    s = spec_from_file_location("receiver_resolution", HERE / "resolution.py")
    r = module_from_spec(s)
    s.loader.exec_module(r)
    r.audit()
    disputed = b'{"tick":0,"outward_numerators_hex":["-2","0"],"peer_numerators_hex":["1","0"]}'
    with pytest.raises(ValueError, match="disputed copies"):
        list(r.read_pairs([disputed]))
