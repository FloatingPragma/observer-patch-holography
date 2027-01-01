"""Test two shorter permission lists on one representative per split pattern."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
P = A["P"]
FOUR = "A0 B0 C0 A0 A1 C1 B1 A1"
THREE = "A0 B0 C1 A1 B1 C0"


def acquire(lab, archive):
    width, sense = lab["mount"]
    a, ids, cells, _, _, j = P["L"]["layout"](width, sense)
    quiet = P["A"]["Settlement"](a).advance()
    records = {}
    bills = {}
    for tag, cfg, turn in P["Q"]["programs"]():
        # Vary both orientations and gate order. Read the pattern from V.
        if int(tag[1]) != int(tag[0]) or turn != int(int(tag[0]) in (1, 2, 5, 6)):
            continue
        start = P["prepare"](quiet, ids, cells, cfg, turn)
        for reverse in (False, True):
            trial = P["release"](start, ids, cells, (0, 0, 0), -1 if reverse else 1)
            for key, word in archive["records"][tag + "0"].items():
                assert trial.words(ids[int(key)]).tobytes().hex() == word
            split = sum(
                int(A["different"](trial, ids[c["v"]])) << i
                for i, c in enumerate(cells)
            )
            row = records.setdefault(str(split), dict(tag=tag))
            assert row["tag"] == tag
            for label, code in (("four", FOUR), ("three", THREE)):
                slots = tuple(("ABC".index(u), bool(int(k))) for u, k in code.split())
                frame, grants = A["transmit"](
                    trial, ids, lab["paths"], j, True, reverse, slots
                )
                assert bills.setdefault(label, grants) == grants
                assert row.setdefault(label, frame) == frame
    assert len(records) == 8
    print(width, len(records), flush=True)
    return dict(mount=[width, sense], records=records, bills=bills)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    orig = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    labs = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    raw = json.dumps(
        [acquire(lab, archive) for lab, archive in zip(labs, orig, strict=True)],
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "short.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
