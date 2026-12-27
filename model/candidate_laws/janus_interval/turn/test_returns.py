"""Agreement on unrestricted openings with the receiver and wait withheld."""

import json

from . import returns


def test_read_arrivals():
    result = returns.collect()
    assert result == json.loads(returns.RECORD.read_text(encoding="utf-8"))
    assert len(result["settings"]) == 6 and set(result["settings"].values()) == {16}
    assert len(result["tied"]) == 16
    assert all(len(triple) == 3 and len(set(triple)) == 1 for triple in result["tied"].values())
