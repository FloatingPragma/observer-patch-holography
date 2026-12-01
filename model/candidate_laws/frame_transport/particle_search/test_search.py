"""The particle search of frame transport: its receipt and the labels of the contents."""
import json
from pathlib import Path

from .. import candidate
from . import study

RECEIPT = json.loads(Path(__file__).with_name('results.json').read_text())


def test_the_contents_of_one_observer_carry_the_labels_of_one_generation():
    report = study.contents()
    assert report == RECEIPT['contents']
    assert report['patterns'] == 32 and len(report['blocks']) == 12
    assert report['patterns_by_class_0_to_5'] == [4, 6, 6, 4, 6, 6]
    labels = {(b['loads_plus_2'], b['loads_minus_3']): (b['colour'], b['weak'], b['hypercharge']) for b in report['blocks']}
    assert labels[1, 1] == ('3', 2, '1/6') and labels[1, 2] == ('3', 1, '2/3') and labels[1, 0] == ('3', 1, '-1/3')
    assert labels[3, 1] == ('1', 2, '-1/2') and labels[3, 0] == ('1', 1, '-1') and labels[0, 1] == ('1', 2, '1/2')
    assert all(b['full_turn_of_the_cell'] == (-1) ** b['loads_minus_3'] for b in report['blocks'])


def test_every_write_keeps_the_class_sum():
    report = study.writes()
    assert report == RECEIPT['writes']
    assert report['pairs_of_blocks'] == 78 and report['pairs_with_a_write'] == 37
    assert report['class_sum_kept_in_all'] and len(report['channels_by_class']) == 21


def test_the_receipt_is_reproduced_and_every_identification_is_open():
    assert study.main(['--check']) == 0
    assert set(candidate.PARTICLE_IDENTIFICATIONS) == {
        'u', 'd', 's', 'c', 'b', 't', 'e', 'mu', 'tau', 'nu-e', 'nu-mu', 'nu-tau', 'photon', 'gluon', 'W', 'Z', 'H'}
    assert all(row['status'] == 'open' for row in candidate.PARTICLE_IDENTIFICATIONS.values())
    assert RECEIPT['registered_load']['directions_on_the_five_levels']['rank'] == 11
    assert all(run['contents_once_repair_is_complete'] for run in RECEIPT['spheres'].values())


def test_four_blocks_are_split_by_the_write_in_both_neutral_seas():
    report = study.lasting()
    assert report == RECEIPT['lasting']
    assert report['neutral_singlet_seas'] == {'(0, 0)': [[0, 1], [1, 0], [1, 1]], '(3, 2)': [[2, 1], [2, 2], [3, 1]]}
    assert report['split_by_the_write_in_both_seas'] == [[0, 2], [1, 2], [2, 0], [3, 0]]
    for name, run in report['federations'].items():
        allowed = {'(0, 0)', '(0, 1)', '(1, 0)', '(1, 1)'} if '0.05' in name else {'(3, 2)', '(3, 1)', '(2, 2)', '(2, 1)'}
        assert set(run['contents_once_repair_is_complete']) <= allowed
