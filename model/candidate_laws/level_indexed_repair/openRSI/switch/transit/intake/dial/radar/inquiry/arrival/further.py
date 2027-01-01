"""Register 21 with 40 on copies. Repeat with larger budgets at two later positions."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "span_native.py"))
A = S["A"]
OUT = HERE / "further.json.gz"


def collect():
    base = A["A"]["R"]["A"]["apparatus"](True)
    labs = {peer: A["A"]["R"]["SWAP"](base, 40, peer) for peer in (21, 23)}
    for peer, (a, idx) in labs.items():
        assert idx[peer] == a.bea and idx[40] == 0
        assert all(a.address(idx[v]) == base.address(v) for v in A["IDS"])
    for n, scale in [(k, 1) for k in S["SHIFT"]] + [(61, 2), (100, 3)]:
        for first, later in S["MENU"]:
            if first + later not in (0, 6):
                continue

            def compare(peer):
                args = (*labs[peer], n, first, later)
                old = S["take"](*args, False, scale)
                assert old == S["take"](*args, True, scale)
                return old

            forecast = compare(21)
            test = compare(23)
            assert forecast[:-1] == test[:-1]
            yield [*test, forecast[-1]]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    raw = json.dumps(list(collect()), separators=(",", ":")).encode()
    print(sha256(raw).hexdigest())
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
