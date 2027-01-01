"""Fresh X/Y registration on longer releases. Retain both collars and compare with the two archives."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
X, Y = (-5, -3), (-4, -2)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates only a missing archive.")
    for name, masks in (("extension", (19, 25)), ("second", (22, 28))):
        runs = list(A["measure"](stop=216, reference=Y, target=X,
                                  masks=masks, priorities=(False,), matched=False))
        raw = json.dumps(runs, separators=(",", ":")).encode()
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(name, sha256(raw).hexdigest())
