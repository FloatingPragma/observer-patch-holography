"""The four stored Janus runs settle again, and a changed record is reported."""

from model.executable_model import laws

from . import replay


def test_stored_runs_replay(capsys):
    assert replay.run([]) == 0
    assert 'Janus: 4 stored runs' in capsys.readouterr().out


def test_a_changed_janus_record_is_reported():
    janus = laws.load('janus')
    row = dict(janus.stored()[0])
    row['seed'] += 1
    same, _ = janus.replay(row)
    assert not same
