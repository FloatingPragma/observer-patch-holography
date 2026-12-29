"""Select the reference repair law by default."""

import pytest

from model import __main__ as cli
from . import laws, reference


def test_reference_selection_and_options(monkeypatch):
    from model.candidate_laws.level_indexed_repair import verify

    assert laws.load() is reference and laws.NAME == reference.NAME == 'level_indexed_repair'
    seen = []
    monkeypatch.setattr(verify, 'replay', lambda row: seen.append(row['run']))
    monkeypatch.setattr(verify, 'scalar_and_ports', lambda: {})
    assert cli.main(['--all']) == 0
    assert len(seen) == 11 and 'LIR-01-PATCH-202' in seen
    with pytest.raises(SystemExit) as err:
        cli.main(['--unknown'])
    assert err.value.code == 2

