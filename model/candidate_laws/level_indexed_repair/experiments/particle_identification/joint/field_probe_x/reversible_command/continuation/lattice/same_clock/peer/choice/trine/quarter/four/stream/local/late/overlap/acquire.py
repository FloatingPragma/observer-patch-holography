"""Native responses at 0 to a choice at the two leaves behind 46."""

from collections import Counter
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "silent.py"))
OP, reserve, admit = OLD["OP"], OLD["reserve"], OLD["admit"]
FILE = HERE / "records.json.gz"


def acquire(row, reverse):
    key = row["key"]
    ids, a = OP["setup"](202, row["reverse"], 1478)
    assert ids == row["ids"] and a.bea == 5
    start, dates = OP["release"](a, ids, OP["PULSES"][key], reverse)
    assert dates == row["at"]
    assert [start.words(u).tobytes().hex() for u in ids] == row["words"]

    def book(b, before):
        return [b.words(u)[len(before.words(u)) :].tobytes().hex() for u in ids]

    def local(b, before):
        return dict(
            word=b.words(0)[len(before.words(0)) :].tobytes().hex(),
            marks=b.front[0, before.credit[0] : b.credit[0]].tolist(),
            fields=OLD["fields"](b),
        )

    blocks = []
    for grants in ((27, 71), (71, 71)):
        base = reserve(start, grants)
        admit(base, grants, reverse=reverse)
        assert base.settled and OLD["prior"](base) == OLD["prior"](start)
        assert base.words(5).tobytes() == start.words(5).tobytes()
        block = dict(lead=book(base, start), menu=[], kept={})
        for amount in range(1, 405):
            b = reserve(base, {0: amount})
            admit(b, {0: amount}, reverse=reverse)
            assert b.settled
            block["menu"].append(local(b, base))
            if amount in (71, 72, 73, 233, 234, 235):
                block["kept"][str(amount)] = book(b, base)
        blocks.append(block)
    x, y = (r["menu"] for r in blocks)
    for i, j in zip(x, y, strict=True):
        assert Counter(bytes.fromhex(i["word"])) == Counter(bytes.fromhex(j["word"]))
    labels = ("word", "marks", "fields")
    diffs = [
        [n for n, (a, b) in enumerate(zip(x, y, strict=True), 1) if a[k] != b[k]]
        for k in labels
    ]
    print(key, row["reverse"], reverse, [(len(d), d[:6]) for d in diffs], flush=True)
    return blocks


def main():
    old = json.loads(decompress((HERE.parent / "late.json.gz").read_bytes()))
    data = {}
    for row in old:
        key = row["key"] + str(int(row["reverse"]))
        data[key] = acquire(row, False)
        assert data[key] == acquire(row, True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(FILE.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    main()
