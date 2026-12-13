"""Replay the count-20 centre readings and their integer certificates."""

import json
from pathlib import Path

from . import neutral_centre as centre


def test_replay():
    saved = json.loads(Path(centre.__file__).with_suffix(".json").read_bytes())
    fresh = centre.read()
    assert fresh["trials"].keys() == saved["trials"].keys()
    centre.verify(fresh, saved)
