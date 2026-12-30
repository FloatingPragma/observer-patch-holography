"""Repeat the registered two-echo measurement on the quiet flight preparations."""

import gzip
import json
import sys
from functools import partial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PULSES = run_path(str(HERE.parent / "acquire.py"))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    two = partial(PULSES["trains"], count=2, modes=("on_reply",))
    data = {
        str(w): PULSES["SOURCE"]["mount"](w, continuation=two, pending_at_20=False)
        for w in (14, 18)
    }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("Both quiet preparations and their controls reproduced.")
