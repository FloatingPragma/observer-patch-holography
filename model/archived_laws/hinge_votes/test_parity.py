"""An exact collision at home zero and the parity that resolves it."""

import json
from pathlib import Path
from flint import fmpq as Q
import pytest
from . import parity


def test_second_square():
    report = parity.experiment()
    if report != json.loads(Path(__file__).with_name("parity.json").read_text()):
        pytest.fail("Changed collision or parity comparison")
    assert (report["patterns"], report["books"], report["ambiguous"]) == (512, 28, 12)
    left, right = report["cases"]
    assert left["key"] == right["key"] == ["6", "18/5", "1", "1"]
    for item in (left, right):
        incoming = sum(Q(x, 5) ** 2 for x in item["words"])
        direct = 1 + (incoming - 3 * Q(2, 5) ** 2) / 20
        assert Q(item["ratio"]) == direct
    assert (left["ratio"], right["ratio"]) == ("149/125", "181/125")
    with pytest.raises(ValueError, match="Invalid second"):
        parity.ratio(6, Q(42, 5), 1)
