"""Repeat the original exposures; enrol the other two payees of each flank."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parent / "acquire.py"))
RIG = NATIVE["RIG"]
original_layout = RIG["layout"]


def extended_layout(level, paths):
    ids, offsets, contacts = original_layout(level, paths)
    disc, coordinates, bearing = RIG["LAB"]["chart"](level, 0)
    homes = {point: home for home, point in coordinates.items()}
    for point in RIG["STATIONS"]:
        for payee in contacts(contacts(point)[1]):
            home = homes[payee]
            ids[payee] = disc.sparse(home)
            offsets[payee] = bearing[home]
    return ids, offsets, contacts


def main(record):
    original = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))
    extra = {}
    # The enrolled set is used solely to copy words and release serials.
    # The original exposure prepares, spends and settles without consulting it.
    with patch.dict(RIG, layout=extended_layout):
        for key, rows in original.items():
            level, radius, reverse, delay = map(int, key.split("/"))
            extra[key] = {}
            for arm, old in rows.items():
                row = NATIVE["exposure"](level, radius, bool(reverse), delay, RIG["ARMS"][arm])
                assert (row["early"], row["total"]) == (old["early"], old["total"])
                for name in old["books"]:
                    assert row["cut"][name] == old["cut"][name]
                    assert row["books"][name] == old["books"][name]
                new = row["books"].keys() - old["books"].keys()
                assert len(new) == 6
                extra[key][arm] = {name: row["books"][name] for name in sorted(new)}
            print(key, flush=True)
    raw = json.dumps(extra, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "payees.json.gz"
    if record and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main(bool(sys.argv[1:]))
