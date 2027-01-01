"""Repeat 30 six-grant blocks on one running bank. Keep the four witnesses' local marks."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
R = run_path(str(HERE / "reports.py"))
from continuation import advance_reserved, reserve  # noqa: E402


def run(k, reverse):
    a = A["prepare"](0, seed=A["FIRST"] + k)
    base = A["Settlement"](a).advance(reverse=reverse)
    start = [int((base.hand[i] - 1) % 3) for i in range(38)]
    bank = reserve(base, {i: 30 for i in R["RIM"]})
    trips = []
    for u, v in R["PAIRS"]:
        witnesses = sorted(int(i) for w in (u, v) for i in a.near[w] if i != a.sink)
        assert len(set(witnesses)) == 4
        others = [i for i in R["RIM"] if i not in (u, v)]
        for order in ((u, v), (v, u)):
            for i in others:
                advance_reserved(bank, {i: 1}, reverse=reverse)
                assert bank.settled
            for i in order:
                before = [len(bank.words(w)) for w in witnesses]
                advance_reserved(bank, {i: 1}, reverse=reverse)
                assert bank.settled
                words = [
                    (bank.words(w)[j:] & 7).tobytes().hex()
                    for w, j in zip(witnesses, before, strict=True)
                ]
                trips.append([i, words])
            assert (bank.hand == base.hand).all()
            assert (bank.stock[: a.sink] == base.stock[: a.sink]).all()
    assert not bank.remaining and bank.stock[a.sink] == 294
    assert (bank.debit[:38] - base.debit[:38] == 90).all()
    return [k, start, trips]


def main():
    output = []
    for k in range(0, A["COUNT"], 512):
        tape = run(k, False)
        assert run(k, True) == tape
        output.append(tape)
    data = (json.dumps(output, separators=(",", ":")) + "\n").encode()
    dest = HERE / "continuous.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(dest.read_bytes()) == data
    print(len(output), "continuous books per traversal", sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions")
    main()
