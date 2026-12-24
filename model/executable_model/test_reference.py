"""``python -m model`` settles the stored runs of the reference repair law again and finds the same records."""

from . import laws, reference


def test_the_model_runs_the_reference_law():
    assert laws.load() is reference and laws.NAME == reference.NAME == 'janus'
    assert reference.run([]) == 0


def test_a_changed_record_is_reported():
    row = dict(reference.stored()[0])
    row['seed'] += 1
    same, _ = reference.replay(row)
    assert not same
