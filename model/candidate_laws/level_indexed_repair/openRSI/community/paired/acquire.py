"""Make 126 preparations per placement. Each admitted grant stands alone."""

from collections import Counter
from gzip import compress, decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
THREE = HERE.parents[2] / "experiments/tidal_shape/reply_area/three"
A = run_path(str(THREE / "acquire.py"))


def collect():
    reference = json.loads(decompress((THREE / "books.json.gz").read_bytes()))
    out = []
    for level in (2, 202):
        baseline = next(
            r
            for r in reference
            if r["kind"] == "work" and r["level"] == level and not r["priority"]
        )
        opening, ids = A["setup"](level, False, "work")
        bank = A["Settlement"](opening).advance()
        assert bank.settled and ids == baseline["sites"]
        assert [bank.words(i).tobytes().hex() for i in ids] == baseline["words"]
        for j, a, b in product(range(14), range(3), range(3)):
            prep = [ids[7]] * j + [ids[4]] * a + [ids[10]] * b
            order = prep + [ids[1]] * (4 * 865)
            child = A["reserve"](bank, Counter(order))
            rows = []
            for n in (len(prep), 865, 865, 865, 865):
                starts = [len(child.words(i)) for i in ids]
                for source in order[:n]:
                    A["advance_reserved"](child, [source])
                    assert child.settled
                del order[:n]
                rows.append(
                    [
                        child.words(i)[s:].tobytes().hex()
                        for i, s in zip(ids, starts, strict=True)
                    ]
                )
            assert not order and not child.remaining
            out.append([level, j, a, b, *rows])
        print("Level", level, 4 * 126 * 865, "primary grants", flush=True)
    return json.dumps(out, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    data = collect()
    path = HERE / "four_cycles.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(data, mtime=0))
    assert decompress(path.read_bytes()) == data
    print("Native local books agree.")
