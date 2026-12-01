import json

import pytest

from .replay import RECEIPT, check, records


def test_offline_observer_histories_and_packet_bound():
    actual = records()
    expected = json.loads(RECEIPT.read_text(encoding="utf-8"))
    check(actual, expected, complete=False)
    assert actual["level1"]["any_predecessor"]["witness"]["confined_entries"] == 13
    with pytest.raises(ValueError, match="coverage"):
        check(actual, expected, complete=True)
    expected["level1"]["packet_fifo"]["changed_loads"] = False
    with pytest.raises(ValueError, match="receipt"):
        check(actual, expected, complete=False)
