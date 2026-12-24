"""Independent and common detector replays."""

import json
from pathlib import Path

import pytest

from . import split


def test_replay():
    path = Path(split.__file__).with_suffix(".json")
    if json.loads(path.read_text(encoding="utf-8")) != split.survey():
        pytest.fail("Janus Pair split controls changed")
