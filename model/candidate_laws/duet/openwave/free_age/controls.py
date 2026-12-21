"""Repeat the reversed-placement experiment using the same release law."""

from functools import partial
import gzip
import json
from pathlib import Path

from . import release

HERE = Path(__file__).resolve().parent
PATH = HERE / "controls48.json.gz"
one = partial(release.one, seed=202612220058, opposite=4)


def save(target, report):
    assert json.loads(target.read_text()) == json.loads(json.dumps(report))


if __name__ == "__main__":
    release.check(PATH, one, 48)
    assert (
        json.loads(gzip.decompress((HERE / "controls.json.gz").read_bytes()))
        == json.loads(gzip.decompress(PATH.read_bytes()))[:24]
    )
