"""The shared checks accept supported rows and reject unsupported rows, evidence and parameters."""

from types import SimpleNamespace

import pytest

from model.evaluation import evaluate as ev


@pytest.fixture
def root(tmp_path, monkeypatch):
    (tmp_path / 'proof.md').write_text('# Shared checks\n\nText.\n', encoding='utf-8')
    (tmp_path / 'data.txt').write_text('one\ntwo\nthree\n', encoding='utf-8')
    monkeypatch.setattr(ev, 'ROOT', tmp_path)
    return tmp_path


def row(**change):
    base = {'id': 'X-1', 'status': 'partial', 'title': 'A property', 'requires': 'A record', 'why': 'A reason',
            'note': 'A note', 'evidence': ['proof.md']}
    return {**base, **change}


def openwave_row(**change):
    base = row(id='OW-01', status='open', evidence=['proof.md'],
               row_review={'expected_mark': '🚧', 'source': 'proof.md', 'reading': 'A reading', 'limit': 'A limit'})
    return {**base, **change}


@pytest.mark.parametrize('source', ['https://example.org/proof', 'proof.md', 'proof.md#shared-checks',
                                    'data.txt#L2', 'data.txt#L1-L3'])
def test_evidence_that_exists(root, source):
    ev.check_source(source)


@pytest.mark.parametrize('source, message', [
    ('missing.py', 'unknown evidence'),
    ('../outside.txt', 'unknown evidence'),
    ('proof.md#no-such-heading', 'unknown Markdown heading'),
    ('data.txt#L2-L9', 'line reference outside'),
])
def test_evidence_that_is_refused(root, source, message):
    with pytest.raises(SystemExit, match=message):
        ev.check_source(source)


def test_supported_rows_pass(root):
    ev.check_row('story', row())
    ev.check_row('story', row(status='demonstrated', collider='https://ldc.floatingpragma.ai/v4/families/'))
    ev.check_row('openwave', openwave_row())
    run = {'label': 'Run', 'url': 'https://ldc.floatingpragma.ai/v4/'}
    ev.check_row('openwave', openwave_row(row_review={**openwave_row()['row_review'], 'ldc_experiment': run}))


@pytest.mark.parametrize('group, bad, message', [
    ('story', row(status='proved'), 'known status'),
    ('story', row(evidence=['proof.md', 'proof.md']), 'distinct evidence'),
    ('story', row(why=''), 'known status'),
    ('story', row(evidence=['missing.py']), 'unknown evidence'),
    ('story', row(status='demonstrated', evidence=['https://example.org/proof']), 'repository evidence'),
    ('story', row(collider='https://example.org/'), 'Collider'),
    ('openwave', openwave_row(row_review={'expected_mark': '🚧', 'source': 'data.txt', 'reading': 'r', 'limit': 'l'}),
     'row review'),
    ('openwave', openwave_row(row_review={'expected_mark': '?', 'source': 'proof.md', 'reading': 'r', 'limit': 'l'}),
     'row review'),
    ('openwave', openwave_row(row_review={**openwave_row()['row_review'],
                                          'ldc_experiment': {'url': 'https://example.org/'}}), 'row review'),
    ('openwave', openwave_row(full_credit={'source': 'proof.md'}), 'full credit'),
])
def test_unsupported_rows_are_refused(root, group, bad, message):
    with pytest.raises(SystemExit, match=message):
        ev.check_row(group, bad)


def test_parameters_name_their_provenance_and_no_forbidden_input():
    good = {'gap': {'value': 1.0, 'quantity': 'repair gap', 'provenance': 'designed'}}
    assert ev.parameter_check(SimpleNamespace(PARAMETERS=good))['status'] == 'pass'
    for bad, words in [
        ({'g': {'value': 3, 'quantity': 'gauge group rank', 'provenance': 'designed'}}, 'declares a gauge group'),
        ({'m': {'value': 0.5, 'quantity': 'electron rest mass', 'provenance': 'designed'}}, 'species rest scale'),
        ({'c': {'value': 2, 'quantity': 'coupling', 'provenance': 'calibrated'}}, 'names the observation'),
        ({'p': {'value': 2, 'quantity': 'coupling', 'provenance': 'guessed'}}, 'provenance must be one of'),
        ({'q': {'value': 2}}, 'missing parameter value or physical quantity'),
    ]:
        result = ev.parameter_check(SimpleNamespace(PARAMETERS=bad))
        assert result['status'] == 'fail' and words in result['detail']
