"""Check all count tables, including the control and held-out records."""

import json
from pathlib import Path
import pytest
from . import receipt


def test_receipt_replay(tmp_path):
    records = sorted(Path(__file__).parent.glob("*.json"))
    assert records
    for path in records:
        data = json.loads(path.read_text())
        target = tmp_path / path.name
        receipt.verify(target, data)
        assert target.read_text() == path.read_text()
        receipt.verify(target, data)
        with pytest.raises(ValueError, match="Replay differs"):
            receipt.verify(target, {})
        assert target.read_text() == path.read_text()
