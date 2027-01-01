"""Read eight native books per preparation and word, under both service traversals."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

L = run_path(str(Path(__file__).resolve().with_name("panel.py")))
A = run_path(str(L["ARMS"] / "acquire.py"))
A["P"]["costs"] = L["costs"]
P = L["P"]


def trials():
    for pr, k, w in L["cases"]():
        if k == 0 and w == (0, 0, 0):
            a = A["apparatus"](pr)
        plan = L["OPEN"][k]
        expected, gates = P["simulate"](plan, w, pr)
        args = a, plan, w, gates
        books, log = A["native"](*args, False)
        assert A["native"](*args, True) == (books, log)
        assert books == expected and log == P["triggers"](books, pr, w)
        yield [pr, k, w, log, [b.hex() for b in books]]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(L["freeze"](), flush=True)
    raw = json.dumps(list(trials()), separators=(",", ":")).encode()
    print(sha256(raw).hexdigest(), flush=True)
    if "--record" in sys.argv:
        with L["BOOK"].open("xb") as f:
            f.write(compress(raw, compresslevel=5, mtime=0))
    assert raw == decompress(L["BOOK"].read_bytes())
