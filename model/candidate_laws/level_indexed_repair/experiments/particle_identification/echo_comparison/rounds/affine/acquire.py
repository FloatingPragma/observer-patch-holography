"""Run one complete sphere twice, switching intake priority on the second run."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
SEED = 613427


def capture():
    bank, paths, digest = LAB["opening"](SEED, False)
    assert bank.settled
    panel = dict(tape=digest, readings=LAB["closes"](bank, paths))
    del bank, paths
    bank, paths, other = LAB["opening"](SEED, True)
    assert bank.settled and LAB["closes"](bank, paths) == panel["readings"]
    panel["reverse"] = other
    return json.dumps(panel, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    raw = capture()
    path = HERE / f"{SEED}.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(SEED, sha256(raw).hexdigest())
