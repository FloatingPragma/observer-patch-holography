"""Run the predicted continuations. Keep reports alive through every clearance."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
W = LAB["W"]
CASES = ("0", "1", "donor 1 plus ")
REQUIRED = (7, 10, 13, 15, 16, 17, 18, 31, 32, 33)
OPTIONAL = (1, 2, 3, 4, 5, 6, 8, 9, 11, 14)


def extend(key, pulse, push, book, marks, seal, shots):
    # Share only identical prefixes. push returns a separate continuation.
    result = []
    cuts = sorted((*REQUIRED, *OPTIONAL))

    def follow(bank, at, step, stops):
        if step < len(cuts):
            j = cuts[step]
            if j in OPTIONAL:
                follow(bank, at, step+1, stops)
            follow(push(bank, j-at), j, step+1, [*stops, j])
            return
        assert at == 33
        first = marks(bank)
        close = seal(pulse, bank, [W])
        before = bank
        for shot in shots[33:41]:
            bank = push(before, 1)
            assert book(before, bank) == shot["books"]
            before = bank
        result.append(dict(stops=stops, first=first, close=close, final=marks(bank),
                           end=seal(pulse, bank, [W])))

    follow(pulse, 0, 0, [])
    assert len(result) == 1024
    print(key, len(result), flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    out = HERE / "next.json.gz"
    encode = LAB["PEER"]["encode"]
    raw = encode(LAB["capture"](10, False, extension=(CASES, extend)))
    assert raw == encode(LAB["capture"](14, True, extension=(CASES, extend)))
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(len(raw), len(out.read_bytes()), sha256(raw).hexdigest())
