"""Keep all grants but release both shutter groups before the first fork."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
L = A["L"]
normal = L["grants"]


def early(stages, word, out, query):
    commands = list(normal(stages, word, out, query))
    commands[1], commands[2] = commands[2], commands[1]
    return commands


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    runs = {}
    for level in (4, 5, 202):
        lab = L["build"](level)
        rows = runs[level] = {}
        L["grants"] = early
        for bits in ("1100", "0011", "1111"):
            signs = tuple(map(int, bits))
            for q in (1, 2):
                for rev in (False, True):
                    b, counts = A["shoot"](lab, signs, "0000", q, rev)
                    assert b.words(lab[-1])[0] // 8 == 0
                    record = [counts, b.tape.tobytes().hex()]
                    assert record == rows.setdefault(bits + str(q), record)
    raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "early.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
