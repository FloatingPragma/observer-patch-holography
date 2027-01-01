"""Test whether 7 can tell the earlier payer if the next funding is hidden."""
from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
step, index = A["step"], A["index"]


def capture(anchor=54):
    result = {}
    if anchor != 54:
        old = json.loads(decompress((HERE / "paths.json.gz").read_bytes()))
    budget = A["BUDGET"] + Counter({81: 1})
    for ids, rev, name, src in A["BASE"]["peer_sources"](7, anchor=anchor):
        if name not in A["LAB"]["SHORT"]:
            continue
        panels = {}
        for k, e in product((25, 26, 48), (0, 1)):
            cut = A["prepare"](src, ids, rev, e, k)
            cases, ending = {}, {}
            for z, extra in product((0, 1), repeat=2):
                b = A["reserve"](cut, budget)
                first = {75: 2*(1-z), 81: z}
                step(b, {**first, int(ids[54]): 1}, limit=2, reverse=rev)
                assert b.credit[ids[54]] == 148 and b.words(ids[54])[-1] == 4+z
                step(b, {81: extra}, limit=6, reverse=rev)
                assert b.credit[7] == 266
                row = {str(u): A["journal"](b, ids[u], index(cut, ids[u]), index(b, ids[u]))
                       for u in (7, anchor)}
                row["words"] = {str(u): b.words(ids[u])[index(cut, ids[u]):].tobytes().hex()
                                for u in (7, 16, 33, 54, 81)}
                # Undo the registration permutation before comparing all books.
                actual = {str(u): b.words(int(ids[u]))[index(src, ids[u]):].tobytes().hex()
                          for u in range(src.a.sink)
                          if index(b, ids[u]) > index(src, ids[u])}
                if anchor == 54:
                    row["all"] = actual
                else:
                    assert actual == old[name][f"{k}/{e}"][f"{z}/{extra}"]["all"]
                cases[f"{z}/{extra}"] = row
                step(b, budget-Counter(first)-Counter({81: extra}), reverse=rev)
                assert b.settled and not b.remaining
                for attr in ("stock", "hand", "sent"):
                    raw = getattr(b, attr).tobytes()
                    assert ending.setdefault(attr, raw) == raw
            panels[f"{k}/{e}"] = cases
        assert result.setdefault(name, panels) == panels
        print(name, rev, flush=True)
    assert set(result) == A["LAB"]["SHORT"]
    return A["dump"](result)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create the archive once.")
    for filename, anchors in [("paths", [54]), ("other", [104, 176])]:
        raw = capture() if anchors == [54] else A["dump"]({
            str(u): json.loads(capture(u)) for u in anchors})
        path = HERE / (filename+".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0, compresslevel=4))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest())
