"""Read the price at 38 and register 40 and 23 under every intake order."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "bill_native.py"))
R = W["A"]["A"]["R"]


def capture():
    device = R["A"]["apparatus"](True)
    out = []
    for order in permutations((10, 38, 40)):
        priority = device.priority.copy()
        assert set(priority[23]) == set(order)
        priority[23] = order
        lab = R["SWAP"](replace(device, priority=priority), 40, 23)
        for n, first, total in product((5, 12), range(3), range(5, 9)):
            data = W["trial"](lab, n, first, total - first, False, 1)
            assert data == W["trial"](lab, n, first, total - first, True, 1)
            out.append([order, data])
        print(order, "24 pairs verified", flush=True)
    return json.dumps(out, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the new panel.")
    raw = capture()
    path = HERE / "outgoing.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
