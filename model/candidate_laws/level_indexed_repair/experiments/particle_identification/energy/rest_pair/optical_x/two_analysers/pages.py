"""Acquire signed pages without changing the existing two-analyzer appointments."""

from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "originals/acquire.py"))
ASSAY = LAB["ASSAY"]
DEST = HERE / "pages.json.gz"


def capture(width, sense, source):
    parent, ids, names, _, gates, _, first = ASSAY["prepare_source"](width, sense, source)
    x = LAB["X"]
    previous = parent.credit + parent.debit
    head = ASSAY["delta"](parent, np.zeros_like(previous), names)
    ink = {str(names[int(i)]): int(parent.a.mask[i]) for i in np.flatnonzero(parent.a.mask)}
    assert not previous[ids[first]] and not previous[ids[x]]
    original = ASSAY["reference_books"]()[f"{sense}/{source}"]
    assert original["first"] == first
    rows = {}
    for key, trial in original["rows"].items():
        p, q = map(int, key.split("/"))
        bank = LAB["FORK"](parent)
        ASSAY["service"](bank, ids, ASSAY["select"](gates, p, q))
        assert not bank.stock[bank.a.sink]
        assert ASSAY["delta"](bank, previous, names) == trial["books"]
        seen = LAB["survey"](bank, ids, names, (first, x))
        rows[key] = {u: view["pages"] for u, view in seen.items()}
        del bank
    return dict(head=head, ink=ink, pages=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    records = {}
    for sense in (-1, 1):
        for source in ASSAY["BOARD"]["SOURCES"]:
            row = capture(3, sense, source)
            assert row == capture(4, sense, source)
            records[f"{sense}/{source}"] = row
            print(sense, source, len(row["pages"]), flush=True)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with DEST.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(DEST.read_bytes()) == raw
    print(sha256(raw).hexdigest(), DEST.stat().st_size)
