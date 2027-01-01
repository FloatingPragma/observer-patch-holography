"""Price a second triple at 38 on an isolated copy before the comparison."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "span_native.py"))
A = S["A"]
OUT = HERE / "bill.json.gz"


def trial(lab, n, a, b, reverse, scale):
    price = []

    def ask(bank, idx):
        prefix = bank.words(idx[38]).tobytes()
        paid, pages = A["S"]["buy"](bank, idx, [38] * 6)
        assert bank.words(idx[38]).tobytes() == prefix
        price.extend((len(prefix), paid, pages))

    row = S["take"](*lab, n, a, b, reverse, scale, ask)
    return [*row, price]


def collect():
    lab = A["A"]["R"]["SWAP"](A["A"]["R"]["A"]["apparatus"](True), 40, 23)
    for n, scale in [(x, 1) for x in S["SHIFT"]] + [(61, 2), (100, 3)]:
        for total in (5, 6, 7):
            for a in range(total + 1):
                result = trial(lab, n, a, total - a, False, scale)
                assert trial(lab, n, a, total - a, True, scale) == result
                yield result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    raw = json.dumps(list(collect()), separators=(",", ":")).encode()
    print(sha256(raw).hexdigest())
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
