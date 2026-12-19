"""The Unison Arc adapter settles a reference run again, matches the stored records and reads one shared history."""

import hashlib
import shutil

import pytest

from model.candidate_laws.unison.round_screen import law

from . import arc, laws


def digests(folder):
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.iterdir())}


def test_level_zero_settles_to_the_stored_records(tmp_path):
    stored = digests(law.ROOT / '1801')
    row = arc.replay(0, 1801, tmp_path, law.ROOT)
    assert row['records'].startswith('identical'), row
    assert row['homes'] == 20 and row['receivers'] == [0, 19] and len(row['active_sha256']) == 64
    assert digests(law.ROOT / '1801') == stored
    assert laws.load() is arc and arc.launches(0) == [] and arc.launches(3) == [(1, None, 2**18)]


def test_a_changed_record_is_reported(tmp_path):
    records = tmp_path / 'records'
    shutil.copytree(law.ROOT / '1801', records / '1801')
    home = records / '1801' / 'home.json'
    home.write_bytes(home.read_bytes().replace(b'"seed":1801', b'"seed":1802'))
    row = arc.replay(0, 1801, tmp_path / 'new', records)
    assert row['records'] == 'home.json differs'
    assert 'differ' in arc.line(row)


def test_the_stored_records_are_never_a_target():
    stored = digests(law.ROOT / '1801')
    with pytest.raises(ValueError, match='stored records'):
        arc.replay(0, 1801, law.ROOT, law.ROOT)
    assert digests(law.ROOT / '1801') == stored
