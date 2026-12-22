"""Independent verification of the hand change on the ordinary challenged starts."""

import json

import pytest

from . import compare, settle

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def test_shuttle_regeneration():
    archive = json.loads((settle.HERE / "shuttle.json").read_bytes())
    rows = archive.pop("cases")
    assert list(rows) == list(compare.KEYS)
    assert archive.pop("implementation") == settle.s.digest(
        compare.Path(compare.shuttle.__file__)
    )
    assert archive.pop("check") == "Shuttle on the four rejected openings"
    assert archive == settle.filter_pin()
    for key, row in rows.items():
        assert compare.case((None, None, key, int(key))) == (key, row)
        assert row["shuttle_reads"] > row["thread_reads"] > 0 and row["changed"] > 0
