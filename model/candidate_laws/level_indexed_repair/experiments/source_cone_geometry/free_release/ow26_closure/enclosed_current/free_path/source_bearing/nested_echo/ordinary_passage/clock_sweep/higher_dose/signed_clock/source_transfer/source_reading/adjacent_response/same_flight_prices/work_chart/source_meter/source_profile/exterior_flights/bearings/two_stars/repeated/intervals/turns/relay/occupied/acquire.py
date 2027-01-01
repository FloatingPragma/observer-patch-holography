"""One extra unit on the first receipt from 18. No change to the opening."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PILOT = run_path(str(HERE.parent / "acquire.py"))
S = PILOT["S"]


def capture():
    previous = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    data = {False: {}, True: {}}
    for mesh, reverse, key, src, pair in S["sources"]():
        old = previous[key]
        assert PILOT["local"](src) == old["at_cut"]
        assert PILOT["measure"](src, "free", reverse) == old["free"]
        row = PILOT["measure"](src, "pilot", reverse, amount=2)
        sites = sorted(map(int, row["words"]))
        panel = {"pilot": row, "sink": int(mesh.sink)}
        panel["opening"] = {str(u): [int(src.stock[u]), int(src.hand[u])] for u in sites}
        panel["roster"] = {str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()] for u in sites}
        data[reverse][key] = panel
        print(key, reverse, [list(bytes.fromhex(row["words"][u])[:15]) for u in ("7", "16")],
              {k: row[k] == old["free"][k] for k in ("receipt", "reply", "marks_from_7")}, flush=True)
    assert data[False] == data[True]
    return json.dumps(data[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    raw = capture()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
