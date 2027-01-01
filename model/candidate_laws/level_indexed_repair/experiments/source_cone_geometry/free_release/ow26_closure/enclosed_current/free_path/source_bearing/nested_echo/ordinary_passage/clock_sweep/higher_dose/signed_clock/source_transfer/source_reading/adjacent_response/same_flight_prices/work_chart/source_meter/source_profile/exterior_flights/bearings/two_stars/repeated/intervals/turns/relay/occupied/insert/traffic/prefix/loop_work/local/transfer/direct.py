"""Move the payment at 54 itself and retain the reading at 7 through U57."""
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
TRIAL = run_path(str(HERE / "acquire.py"))
A = TRIAL["A"]
step, index = A["step"], A["index"]


def capture(cross):
    records = {}
    sources = A["BASE"]["peer_sources"]
    same = A["BASE"]["same_books"]
    for first, second, third in zip(sources(29), sources(75), sources(7, anchor=54), strict=True):
        ids, rev, name, source = first
        if name not in A["LAB"]["SHORT"]:
            continue
        assert first[1:3] == second[1:3] == third[1:3]
        assert np.array_equal(ids, second[0])
        unchanged = np.arange(source.a.sink+1)
        swapped = third[0][ids]
        for e in (0, 1):
            cuts = [A["prepare"](u, idx, rev, e, 48) for idx, _, _, u in (first, second, third)]
            same(cuts[0], cuts[1], unchanged)
            same(cuts[0], cuts[2], swapped)
            cases, reference = {}, {}
            for f in ((0, 2) if cross else range(3)):
                starts = []
                for c, i in zip(cuts, (54, 54, 0), strict=True):
                    b = A["reserve"](c, {i: 1, 14: 1, 48: 1, 81: int(cross)})
                    step(b, {i: f, 81: int(cross)}, limit=10, reverse=rev)
                    starts.append(b)
                same(starts[0], starts[2], swapped)
                same(starts[0], starts[1], unchanged)
                assert starts[0].credit[0] == 256+e and starts[0].words(0)[-1] == 5
                prior = {str(u): A["journal"](starts[2], v, index(cuts[2], v), index(starts[2], v))
                         for u, v in [(7, 7), (54, 0)]}
                for x, y in product((0, 1), repeat=2):
                    row = {"prior": prior}
                    banks = []
                    for j, peer in enumerate((29, 75)):
                        b = TRIAL["through95"](starts[j], rev, x, y)
                        banks.append(b)
                        for u in (16, peer):
                            v = ids[u]
                            row[f"{u}/{peer}"] = A["journal"](b, v, index(cuts[j], v), index(b, v))
                        if j == 0:
                            row["words"] = {str(u): b.words(ids[u])[
                                index(cuts[j], ids[u]):].tobytes().hex() for u in TRIAL["SITES"]}
                            row["split"] = {str(u): index(starts[j], ids[u])-index(cuts[j], ids[u])
                                            for u in TRIAL["SITES"]}
                        step(b, {54: 2-f}, reverse=rev)
                        assert b.settled and not b.remaining
                        for attr in ("stock", "hand", "sent"):
                            value = getattr(b, attr).tobytes()
                            assert reference.setdefault(attr, value) == value
                    same(*banks, unchanged)
                    cases[f"{f}/{x}/{y}"] = row
            assert records.setdefault(name, {}).setdefault(str(e), cases) == cases
            print(name, rev, e, flush=True)
    assert set(records) == A["LAB"]["SHORT"]
    return A["dump"](records)


if __name__ == "__main__":
    cross = "--cross" in sys.argv
    args = [a for a in sys.argv[1:] if a != "--cross"]
    if not __debug__ or args not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create the archive once.")
    raw = capture(cross)
    path = HERE / ("cross.json.gz" if cross else "direct.json.gz")
    if args:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0, compresslevel=4))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
