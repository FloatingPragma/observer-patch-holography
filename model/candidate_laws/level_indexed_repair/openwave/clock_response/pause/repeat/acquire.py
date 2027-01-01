"""Use the previous mounted protocol up to the cut and retain P's successive replies."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
READER = run_path(str(HERE / "check.py"))


def trial(lab, ids, sites, save, a, b, length, arm):
    p, h, _, s, x, _, _ = sites
    cp = lab.b

    def now():
        return cp.debit + cp.credit

    def settle():
        for _ in range(4):
            for i in (ids[x], ids[s]):
                lab.command([i] * min(3, int(cp.stock[i]) - 1))
        assert cp.stock[ids[s]] == cp.stock[ids[x]] == 1

    def tick():
        lab.command([ids[h]] * 3)

    def send(letter):
        start = int(cp.credit[ids[p]])
        lab.funds(s if letter == "S" else x, 1)
        settle()
        tick()
        # P receives one H delimiter and zero or one S receipt.
        value = int(cp.credit[ids[p]]) - start - 1
        assert value in (0, 1)
        return str(value)

    origin = now()
    lab.funds(s, a)
    lab.funds(x, b)
    settle()
    for _ in range(length):
        tick()
        settle()
    before = lab.pages(origin)
    at = now()
    bits = word = ""
    while letter := READER["command"](arm, bits):
        word += letter
        bits += send(letter)
    probe = lab.pages(at)
    at = now()
    for _ in range(8):
        send("S")
    return [before, word, probe, lab.pages(at)]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing file.")
    panels = list(PARENT["acquire"](READER["CASES"], trial))
    raw = json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()
    book = READER["BOOK"]
    if sys.argv[1:]:
        with book.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(book.read_bytes()) == raw
    print(sha256(raw).hexdigest())
