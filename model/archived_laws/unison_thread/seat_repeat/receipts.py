"""Reopen the settled archive, verify two further deliveries and retain meter columns."""

from pathlib import Path
import json
import sys

import numpy as np

from .. import law, run
from ..seat_stock import observed as source

HERE = Path(__file__).parent
KEY = "L3-1513001"
ROW = [201, 206, 262, 268]
CONTACTS = [[201, 262], [201, 206], [262, 268]]


def fixed_rows(data):
    rows = source.shapes(data["lab"])
    subset = rows[(rows[:, 1:] == ROW).all(axis=1)]
    return subset[source.eligible(subset, data["words"])]


def extract(folder):
    manifest = source.PINS[KEY] / "manifest.json"
    case = json.loads(manifest.read_bytes())["cases"][KEY]
    if case["files"] != {f: source.digest(folder / f) for f in run.booking.FILES}:
        raise ValueError("wrong original")
    log = json.loads((folder / "home.json").read_bytes())
    with (
        np.load(folder / "pass.npz") as readings,
        np.load(folder / "versions.npz") as versions,
    ):
        tape, book = dict(readings), dict(versions)
    law.audit(log, tape, book)
    data = source.load(KEY)
    labels = fixed_rows(data)[:, 0]
    seals = []
    previous = None
    for h in (201, 262):
        info, observed, hand, seal = law.deliver(log, tape, book, h)
        if (
            seal["receiver"] != h
            or seal["active_sha256"] != case["seals"][0]["active_sha256"]
            or "seed" in info
        ):
            raise ValueError("unmatched seal")
        np.testing.assert_array_equal(observed["lab"], data["lab"])
        word = (
            source.settle.reader.sphere._codes(info)
            .reshape(source.N, -1, 3)
            .transpose(1, 0, 2)
        )
        np.testing.assert_array_equal(word, data["words"])
        np.testing.assert_array_equal(hand, data["hand"])
        edges = {
            tuple(ends): idx
            for idx, ends in enumerate(source.settle.reader.layout(info).pair)
        }
        idx = [edges[tuple(ends)] for ends in CONTACTS]
        meters = {
            k: observed[k][labels[:, None], idx].tolist() for k in ("lo", "hi", "close")
        }
        if previous is not None and previous != meters:
            raise ValueError("different readings")
        previous = meters
        seals.append(seal)
        del info, observed, hand, word
    return dict(
        key=KEY,
        source=source.digest(manifest),
        seals=seals,
        labels=(labels + 1).tolist(),
        contacts=CONTACTS,
        **meters,
    )


if __name__ == "__main__":
    print(json.dumps(extract(Path(sys.argv[1]) / KEY), indent=1))
