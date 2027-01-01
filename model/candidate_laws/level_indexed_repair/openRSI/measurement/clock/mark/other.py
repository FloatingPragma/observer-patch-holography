"""Probe after N, keeping exactly the same writer and X registered as at Z."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
Q = A["Q"]


def panel(base, t):
    quiet, ids, cells, e, g, u, x, j = A["start"](base, t)
    y = cells[t]["y"]
    seen = {}
    for tag, cfg, turn in Q["Q"]["programs"]():
        # V at the selected outlet and the unused writer independently varied.
        shift = 1 if t else 2
        if t != turn or (int(tag[0]), int(tag[1])) not in {
            (2 * d, (d * shift) ^ (b << t)) for d in range(2) for b in range(2)
        }:
            continue
        prep = Q["prepare"](quiet, ids, cells, cfg, t)
        for rev in (False, True):
            b = Q["release"](prep, ids, cells, (1, 1, 1), -1 if rev else 1)
            old = base["records"][tag + "7"]
            assert all(
                b.words(ids[int(h)]).tobytes().hex() == word for h, word in old.items()
            )
            reply = {"direct": A["readings"](ids, b, e, x, j)}
            for n in (2, 3):
                after = A["release"](b, ids, {g: n}, rev)
                reply[str(n)] = A["readings"](ids, after, e, x, j)
                reply[str(n)]["y"] = after.words(ids[y]).tobytes().hex()
            assert seen.setdefault(tag, reply) == reply
    assert len(seen) == 4
    print(base["mount"], t, sorted(seen), flush=True)
    return dict(mount=base["mount"], turn=t, sites=[e, g, x, y, j], trials=seen)


def main():
    data = json.loads(decompress((A["SOURCE"] / "books.json.gz").read_bytes()))
    raw = json.dumps(
        [panel(lab, t) for lab in data for t in (0, 1)],
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "other.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. --record is for the first acquisition only."
        )
    main()
