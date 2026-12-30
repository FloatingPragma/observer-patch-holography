"""Crop the archived two-reply preparation at complete native service cuts."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "feedback/replies.py"))
S = R["S"]


def sample(width, reverse):
    cuts = {}

    def snap(bank, loc, pending, accepted, reports, delay):
        c = int(bank.sent[loc[R["F"]], S["chart"](R["F"]).index(R["R"])])
        if c in (200, 350) and c not in cuts:
            cuts[c] = {
                u: bank.words(i).tobytes()
                for u, i in loc.items()
                if bank.credit[i] + bank.debit[i]
            }
            assert bank.sent[loc[1945], S["chart"](1945).index(1950)] == 2 * c - 1

    raw = S["trial"](640, width, reverse, reply_mark=(437, 637), checkpoint=snap)
    archive = R["CLOCK"]["G"]["load"](HERE.parent / "feedback/marks.json.gz")["437/637"]
    assert all(raw[u] == w for u, w in archive.items())
    return {
        str(u): w[len(cuts[200].get(u, b"")) :].hex()
        for u, w in cuts[350].items()
        if w != cuts[200].get(u, b"")
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions.")
    row = sample(2, False)
    print("Cropped the original pair of replies", flush=True)
    assert row == sample(3, True)
    data = json.dumps(row, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "held.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as file:
            file.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == data
    print("Both collars agree.")
