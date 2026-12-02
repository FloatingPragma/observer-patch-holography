"""Regression tests for duplicate-key-rejecting JSON loads."""

from __future__ import annotations

import pytest

import strict_json


def test_nested_duplicate_key_is_rejected() -> None:
    with pytest.raises(strict_json.DuplicateKeyError, match="duplicate JSON key 'id'"):
        strict_json.loads('{"row": {"id": "first", "id": "second"}}')


def test_distinct_keys_decode_normally() -> None:
    assert strict_json.loads('{"row": {"id": "only"}}') == {
        "row": {"id": "only"}
    }


def test_receipt_counts_and_source_identifiers_keep_their_types(tmp_path) -> None:
    receipt = tmp_path / "receipt.json"
    expected = {"source": 0, "counts": [1, 0]}
    receipt.write_text('{"counts": [1, 0], "source": 0}')
    assert strict_json.matches(receipt, expected)
    for changed in ('{"source":false,"counts":[1,0]}', '{"source":0,"counts":[1.0,0]}'):
        receipt.write_text(changed)
        assert not strict_json.matches(receipt, expected)
    receipt.write_text('{"source":42,"counts":[1,0],"source":0}')
    with pytest.raises(strict_json.DuplicateKeyError):
        strict_json.matches(receipt, expected)
