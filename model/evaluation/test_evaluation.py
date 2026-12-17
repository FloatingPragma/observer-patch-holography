"""The scorecard of the reciprocal seam law is current, and the evaluator rejects unsupported rows."""

import copy
import json

import pytest

from model.evaluation import evaluate as ev

ASSESSMENT = json.loads(ev.ASSESSMENT.read_text(encoding='utf-8'))


@pytest.fixture(scope='module')
def result():
    return ev.evaluate()


def rows(data):
    return {r['id']: r for g in data['groups'] for r in g['criteria']}


def test_checks_pass_and_files_are_current(result, capsys):
    assert all(c['status'] == 'pass' for c in result['checks'].values())
    for path, text in ev.outputs(result).items():
        assert path.read_text(encoding='utf-8') == text, f'{path.name} is stale; run python -m model evaluate --write'


def test_openwave_group_keeps_the_fields_of_the_atlas(result):
    (group,) = [g for g in result['requirements'] if g['id'] == 'openwave']
    assert group['source_revision'] and len(group['criteria']) == 31
    for n, row in enumerate(group['criteria'], 1):
        assert row['id'] == f'OW-{n:02d}' and row['upstream_number'] == n
        assert row['status'] in {'demonstrated', 'partial', 'open'}
        assert row['row_review']['source'] in row['evidence']
        assert any('/MODELS.md#L' in url for url in row['sources'])


@pytest.mark.parametrize('change, message', [
    (lambda r: r['H-BALL']['evidence'].append('model/no_such_file.py'), 'unknown evidence'),
    (lambda r: r['H-BALL'].update(evidence=['https://example.org/proof']), 'repository evidence'),
    (lambda r: r['FT-SEAM']['evidence'].append('model/candidate_laws/reciprocal_seam_v5/SPEC.md#no-such-heading'),
     'unknown Markdown heading'),
    (lambda r: r['G1'].update(status='proved'), 'known status'),
    (lambda r: r['OW-04']['row_review'].update(source='model/candidate_laws/reciprocal_seam_v5/SPEC.md'), 'row review'),
    (lambda r: r['W-BALL'].update(collider='https://example.org/'), 'Collider'),
])
def test_unsupported_rows_are_rejected(monkeypatch, tmp_path, change, message):
    data = copy.deepcopy(ASSESSMENT)
    change(rows(data))
    path = tmp_path / 'assessment.json'
    path.write_text(json.dumps(data, ensure_ascii=False), encoding='utf-8')
    monkeypatch.setattr(ev, 'ASSESSMENT', path)
    with pytest.raises(SystemExit, match=message):
        ev.evaluate()


def test_one_criterion(result, monkeypatch, capsys):
    monkeypatch.setattr(ev, 'evaluate', lambda: result)
    assert ev.main(['--criterion', 'ft-confluence']) == 0
    out = capsys.readouterr().out
    assert out.startswith('FT-CONFLUENCE\n') and 'Demonstrated' in out and 'Consensus.lean' in out
