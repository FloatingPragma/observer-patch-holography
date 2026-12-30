"""Follow two isolated paid releases and assay the second catch on disposable copies."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
a = run_path(str(HERE.parent / "acquire.py"))
lab = a["test"]


def landing(words, source):
    keep = []
    for u, hexadecimal in words.items():
        balance = int(u == source) + sum(
            1 if w >= 3 else -1 for w in bytes.fromhex(hexadecimal)
        )
        if balance:
            assert balance == 1
            keep.append(u)
    (end,) = keep
    return end


def acquire(width):
    def protocol(opening, pay):
        first, first_words = pay(opening, {lab["C"]: 1})
        stop = landing(first_words, lab["C"])
        replacement, placement = pay(opening, {stop: 1})
        assert not placement
        rows = {}
        for name, base in (("routed", first), ("direct", replacement)):
            second, words = pay(base, {lab["L"]: 1})
            target = landing(words, lab["L"])
            before, after = (pay(bank, {target: 1})[1] for bank in (base, second))
            rows[name] = [words, before, after]
        return [first_words, rows]

    runs = a["base"]["acquire"](width, lab["programs"], inquiry=protocol, tail=100)
    return {mode: rows["rows"] for mode, rows in runs.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All routed and direct-deposit pairs agree on both collars.")
