"""Fresh bounded placements for the echo prediction. No imposed clock or later grants."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def collect():
    native = run_path(str(HERE.parent / "acquire.py"))
    # This private copy of the preparation changes only the selected sites.
    native["SITES"][202] = [0, 3, 5, 7, 12, 14, 16, 33, 18, 9, 20, 2]
    cases = []
    for reverse in (False, True):
        for source in (None, 19, 21):
            if source is None:
                kind, extension = "work", None
            else:
                kind, extension = "long", [8, source]
            prep, ids = native["setup"](202, reverse, kind, extension)
            if extension:
                prep.stock[source] = 24001
            r = native["measure"](prep, ids, kind, False)
            assert r == native["measure"](prep, ids, kind, True)
            r.update(
                kind=kind,
                level=202,
                priority=reverse,
                sites=ids,
                addresses=[prep.address(i) for i in ids],
                sink=prep.sink,
                doors=prep.near[ids].tolist(),
                incoming=prep.priority[ids].tolist(),
                first=prep.hand[ids].tolist(),
                stock=prep.stock[ids].tolist(),
            )
            if extension:
                r["depth"] = 2
            cases.append(r)
    return json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    raw = collect()
    path = HERE / "returns.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("All six records reproduced under both traversals.")
