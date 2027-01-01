"""Fresh two-traversal releases for the 80 positions, retaining every signed word."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "plan.py"))
P = B["P"]
A = run_path(str(HERE.parent.parent / "acquire.py"))
A["P"].update(
    TURNS=P["TURNS"],
    BUDGET=P["BUDGET"],
    costs=lambda pulses: dict(Counter(v for g in pulses for v in g)),
)
OUT = HERE / "books.json.gz"


def generate():
    for pr in (False, True):
        a = A["apparatus"](pr)
        for k, plan in B["openings"]().items():
            word = B["PULSES"]
            expected, grants = P["simulate"](plan, word, pr)
            args = a, plan, word, grants
            b, log = A["native"](*args, False)
            assert (b, log) == A["native"](*args, True)
            assert b == expected and log == P["triggers"](b, pr, word)
            assert len(log) == sum(map(len, word))
            yield [pr, plan, log, [s.hex() for s in b]]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panel = []
    for row in generate():
        panel.append(row)
        if len(panel) % 20 == 0:
            print(len(panel), flush=True)
    raw = json.dumps(panel, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest(), flush=True)
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, compresslevel=5, mtime=0))
    assert raw == decompress(OUT.read_bytes())
