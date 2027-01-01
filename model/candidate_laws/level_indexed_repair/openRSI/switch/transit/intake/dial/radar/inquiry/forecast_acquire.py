"""Ask 168 and then 18 and 0 for an earlier warning at 131."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
OUT = HERE / "warning.json.gz"


def acquire(peer):
    output = OUT if peer == 168 else HERE / f"peer{peer}.json.gz"
    d = json.loads(decompress(A["OUT"].read_bytes()))
    out = {}
    settings = [(n,) for n in A["BUYERS"]] + list(
        combinations_with_replacement(A["BUYERS"], 2)
    )
    for reverse in (False, True):
        take, g, start, ix = A["apparatus"](reverse, peer)
        assert g.sink == d["sink"]
        for buyers in settings:
            key = "-".join(map(str, buyers))
            words, marks, trigger = take(buyers, 131, "close117", 1)
            for u in words:
                assert d["roster"][str(u)] == [
                    g.near[u].tolist(),
                    g.priority[u].tolist(),
                    int(start.credit[ix[u]]),
                ]
            row = dict(words=words, marks={peer: marks}, trigger=trigger)
            assert out.setdefault(key, row) == row
        print(reverse, len(out), flush=True)
    if peer != 168:
        base = json.loads(decompress(OUT.read_bytes()))
        assert out.keys() == base.keys()
        for key, row in out.items():
            assert row["trigger"] == base[key]["trigger"]
            assert {str(u): v for u, v in row["words"].items()} == base[key]["words"]
        out = {k: v["marks"][peer] for k, v in out.items()}
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    if not output.exists():
        with output.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(output.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    acquire(168)
    acquire(18)
    acquire(0)
