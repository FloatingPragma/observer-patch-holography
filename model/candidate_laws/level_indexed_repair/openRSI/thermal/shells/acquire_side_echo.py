"""Native check of SIDE_ECHO_PLAN.md. See SIDE_ECHO.md."""

from bz2 import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_listener.py"))
FILE = HERE / "side_echo.json.bz2"
PLAN = "f7f508d9f4b747527d81574c340b034769ac24918ba08ba77e7a3953d4bba555"


def settings():
    for budget in (31, 60):
        for arm in ([], [4232], [4640]):
            yield budget, arm


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates an absent archive.")
    assert sha256((HERE / "SIDE_ECHO_PLAN.md").read_bytes()).hexdigest() == PLAN
    raw = json.dumps(A["acquire"](settings), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(compress(raw))
    assert decompress(FILE.read_bytes()) == raw
