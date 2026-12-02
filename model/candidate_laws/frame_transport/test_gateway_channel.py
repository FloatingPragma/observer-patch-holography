from unittest.mock import Mock

import pytest

from . import gateway_channel


@pytest.fixture
def receipt(monkeypatch):
    path = Mock()
    monkeypatch.setattr(gateway_channel, 'RECEIPT', path)
    monkeypatch.setattr(gateway_channel, 'run', lambda: {'counts': 1, 'read': {'equal': 0.125}})
    return path


@pytest.mark.parametrize('stored', [
    '{"counts": 1, "read": {"equal": 99, "equal": 0.125}}',
    '{"counts": 1, "read": {"equal": NaN}}',
    '{"counts": 1, "read": {"equal": Infinity}}',
    '{"counts": 1, "read": {}}',
    '{"counts": 1, "read": {"equal": 0.125, "other": 0}}',
    '{"counts": true, "read": {"equal": 0.125}}',
    '{"counts": 1.0, "read": {"equal": 0.125}}',
    '{"counts": 1, "read": {"equal": 0.12500000000000000000001}}',
])
def test_replay_rejects_ambiguous_or_mismatched_results(receipt, stored):
    receipt.read_text.return_value = stored
    with pytest.raises((ValueError, SystemExit)):
        gateway_channel.main([])


def test_replay_accepts_equivalent_decimal_notation_and_field_order(receipt):
    receipt.read_text.return_value = '{"read": {"equal": 1.250e-1}, "counts": 1}'
    gateway_channel.main([])
