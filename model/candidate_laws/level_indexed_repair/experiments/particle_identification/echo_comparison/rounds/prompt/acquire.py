"""Settle both preparations and retain the nine local payment words."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))["R"]
SEED = 962053
HOMES = (132, 144, 146, 148, 151, 157, 158, 781, 782)


def capture(reverse):
    bank = LAB["acquire"](SEED, reverse)
    assert bank.settled
    words = {}
    for u in HOMES:
        # Positive for issue, negative for receipt. Use one plus the address.
        key = [1+int(v) for v in bank.a.near[u]] + [-1-int(v) for v in bank.a.priority[u]]
        words[str(u)] = [key[i] for i in bank.words(u) & 7]
        assert all(words[str(u)])
    return dict(tape=sha256(bank.tape).hexdigest(), words=words)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a fresh file.")
    runs = [capture(flip) for flip in (False, True)]
    raw = json.dumps(runs, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / f"{SEED}.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(SEED, *(r["tape"] for r in runs), sha256(raw).hexdigest())
