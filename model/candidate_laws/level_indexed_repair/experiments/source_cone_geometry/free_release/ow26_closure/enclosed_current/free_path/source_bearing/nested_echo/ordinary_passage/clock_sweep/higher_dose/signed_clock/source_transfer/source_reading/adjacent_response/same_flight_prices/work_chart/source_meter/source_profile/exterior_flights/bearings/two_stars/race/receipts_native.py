"""Register the receipt comparisons at 52 and 35 on independent copies."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
collect = run_path(str(HERE / "partners_native.py"))["acquire"]
PAIRS = ((52, 33), (52, 7), (52, 35), (52, 79), (16, 33))
AT35 = ((0, 35), (56, 35), (18, 35), (42, 35), (16, 35))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record saves a new archive.")
    for name, pairs in (("receipts", PAIRS), ("at35", AT35)):
        raw = collect(pairs)
        out = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not out.exists():
            with out.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(out.read_bytes()) == raw
        print(name, sha256(raw).hexdigest())
