"""The Unison Spindle adapter settles the stored runs again, matches the records and reads one shared history.

The arrays of ``pass.npz`` and ``versions.npz`` depend on the platform's linear algebra, so these tests compare them only
where the stored records name the running platform. ``home.json`` and the integer receipts are compared everywhere.
"""

import hashlib
import json
import shutil

import numpy as np
import pytest

from . import laws, spindle

RECORDS, MANIFEST = spindle.stores()[0]
RUNS = spindle.runs(MANIFEST)


def digests(folder):
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.iterdir())}


def test_the_model_runs_spindle_on_eight_stored_runs():
    assert laws.load() is spindle and laws.NAME == spindle.NAME == 'unison_spindle'
    assert RUNS == [(1, 6092), (1, 7092), (1, 8092), (1, 9092), (2, 6093), (2, 7093), (2, 8093), (2, 9093)]
    assert spindle.platform_tag().count('-') >= 2


@pytest.mark.parametrize('level, seed', RUNS)
def test_every_stored_run_settles_to_its_records(tmp_path, level, seed):
    key = f'L{level}-{seed}'
    stored = digests(RECORDS / key)
    row = spindle.replay(level, seed, tmp_path, RECORDS, MANIFEST)
    # The stored manifest names no platform, so only home.json and the integer receipts are compared here.
    assert row['arrays'] == (MANIFEST[key].get('platform') == spindle.platform_tag())
    assert row['records'] == 'identical' and row['receipts'] == 'match', row
    assert row['homes'] == 20 * 4**level and row['receivers'] == [0, 20 * 4**level - 1]
    assert row['writes'] == MANIFEST[key]['writes'] and len(row['active_sha256']) == 64
    assert not spindle.failed(row) and 'identical' in spindle.line(row)
    assert digests(RECORDS / key) == stored


def copy(tmp_path, key='L1-7092'):
    records = tmp_path / 'records'
    shutil.copytree(RECORDS / key, records / key)
    return records


def test_a_changed_history_is_reported(tmp_path):
    records = copy(tmp_path)
    home = records / 'L1-7092' / 'home.json'
    home.write_bytes(home.read_bytes().replace(b'"seed":7092', b'"seed":7093'))
    row = spindle.replay(1, 7092, tmp_path / 'new', records, MANIFEST)
    assert row['records'] == 'home.json differs' and spindle.failed(row)
    assert 'differs' in spindle.line(row)


def test_a_changed_receipt_is_reported(tmp_path):
    manifest = json.loads(json.dumps(MANIFEST))
    manifest['L1-7092']['receipts'][1]['seal'] += 1
    row = spindle.replay(1, 7092, tmp_path, RECORDS, manifest)
    assert row['receipts'] == 'home 79: seal differs from the stored receipt' and spindle.failed(row)


def test_arrays_are_compared_on_request_or_on_a_matching_platform_tag(tmp_path):
    records = copy(tmp_path)
    with np.load(records / 'L1-7092' / 'pass.npz') as z:
        tape = dict(z)
    tape['close'] = tape['close'] + 1.0
    np.savez_compressed(records / 'L1-7092' / 'pass.npz', **tape)
    quiet = spindle.replay(1, 7092, tmp_path / 'a', records, MANIFEST)
    assert not quiet['arrays'] and quiet['records'] == 'identical'
    asked = spindle.replay(1, 7092, tmp_path / 'b', records, MANIFEST, arrays=True)
    assert asked['arrays'] and asked['records'].startswith('pass.npz') and spindle.failed(asked)
    tagged = json.loads(json.dumps(MANIFEST))
    tagged['L1-7092']['platform'] = spindle.platform_tag()
    row = spindle.replay(1, 7092, tmp_path / 'c', records, tagged)
    assert row['arrays'] and row['records'].startswith('pass.npz')


def test_the_stored_records_are_never_a_target():
    stored = digests(RECORDS / 'L1-7092')
    with pytest.raises(ValueError, match='stored records'):
        spindle.replay(1, 7092, RECORDS, RECORDS, MANIFEST)
    assert digests(RECORDS / 'L1-7092') == stored
