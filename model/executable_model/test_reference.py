"""Select the current reference by default and keep Janus replays explicit."""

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


def test_explicit_janus_replay(capsys):
    assert cli.main(['janus']) == 0
    assert 'Janus: 4 stored runs' in capsys.readouterr().out


def test_a_changed_janus_record_is_reported():
    janus = laws.load('janus')
    row = dict(janus.stored()[0])
    row['seed'] += 1
    same, _ = janus.replay(row)
    assert not same
