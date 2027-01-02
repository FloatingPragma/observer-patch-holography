"""Record serial launches and the later probe on fresh native copies."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement, prepare  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402


def capture():
    plan = run_path(str(HERE / "read.py"))
    panels = []
    for flipped in (False, True):
        parent = Settlement(
            prepare(0, placement=1, seed=5007, stock=4, reverse_priority=flipped)
        ).advance()
        assert parent.settled and list(parent.stock[:38]) == [1] * 38

        def trial(prefix, reverse):
            grants = (*prefix, plan["PROBE"])
            child = reserve(parent, grants)
            cuts = list(map(int, (parent.debit + parent.credit)[:38]))
            records = []
            for i, source in enumerate(grants, 1):
                advance_reserved(child, [source], reverse=reverse)
                assert child.settled and list(child.stock[:38]) == [1] * 38
                assert child.stock[child.a.sink] == parent.stock[parent.a.sink] + i
                assert child.remaining.total() == len(grants) - i
                books = {}
                for u, cut in enumerate(cuts):
                    word = child.words(u)[cut:].tobytes()
                    if word:
                        books[str(u)] = word.hex()
                        cuts[u] += len(word)
                records.append([int(child.progress[0] % 2), books])
            return records

        rows = []
        for prefix in plan["menu"]():
            sample = trial(prefix, False)
            assert sample == trial(prefix, True)
            rows.append([prefix, sample])
        panels.append(rows)
    return panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record only creates an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as output:
            output.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(
        "Native books match both priorities and both traversals.",
        sha256(raw).hexdigest(),
    )
