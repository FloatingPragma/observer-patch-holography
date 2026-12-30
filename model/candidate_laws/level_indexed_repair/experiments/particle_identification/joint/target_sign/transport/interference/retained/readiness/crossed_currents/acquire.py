"""Cross the assayed, matched-work target with paid turns at either adjacent donor."""

import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
study = run_path(str(HERE.parent / "acquire.py"))
read = run_path(str(HERE / "read.py"))
old, lab, post, cut = (study[k] for k in ("OLD", "LAB", "post", "cut"))
T, A, B, Z = (study[k] for k in ("T", "A", "B", "Z"))


def shoot(bank, ids, reporters, sources, *, pilot=False):
    n = len(sources)
    funding = [u for u in sources for _ in range(3)] + [Z] * (27 - 3 * n)
    driver = study["D"]
    cp = post(bank, ids, funding + ([driver] * 22 if pilot else []))
    events = []
    for source in sources:
        before = lab["counts"](cp)
        if pilot:
            assert study["allow"](cp, ids, driver, 3) == [0, 0, 0]
        assert study["allow"](cp, ids, source, 3) == [0, 0, 0]
        assert study["allow"](cp, ids, T, 1) == [0]
        events.append(lab["delta"](cp, before))
    record = {"events": events, "end": cut(cp, ids, reporters)}
    if pilot:
        start = lab["counts"](cp)
        assert study["allow"](cp, ids, driver, 3) == [0, 0, 0]
        record["close"] = lab["delta"](cp, start)
    return record


def run(width):
    reference = read["load"](HERE.parent / "books.json.gz")
    reporters = read["load"](study["PI"] / "joint/recurring_charge/books.json.gz")[
        "reporters"
    ]
    records, reversal = [], []
    for priority, original in enumerate(reference):
        bare, ids, roster = lab["apparatus"](width, priority, False, reporters)
        assert roster == original["roster"]
        arms, pulses = {}, {}
        for role in ("live", "direct"):
            for sign in (-1, 0, 1):
                bank, _ = old["prepare"](bare, ids, reporters, role, sign)
                bank = post(bank, ids, [A] * 3)
                assert study["allow"](bank, ids, A, 3) == [0, 0, 0]
                bank = post(bank, ids, [T] * 3 + [Z] * 3)
                receipt = study["dated"](bank, lambda: study["allow"](bank, ids, T, 16))
                parent = original["cases"][f"{role}/{sign}/3"]
                assert receipt == parent["spent"]
                assert cut(bank, ids, reporters) == parent["cuts"][0]
                for source in (A, B):
                    arms[f"{role}/{sign}/{source}"] = {
                        str(n): shoot(bank, ids, reporters, [source] * n)
                        for n in read["doses"]
                    }
                pulses[f"{role}/{sign}"] = {
                    "".join(word): shoot(
                        bank,
                        ids,
                        reporters,
                        [{"A": A, "B": B}[v] for v in word],
                        pilot=True,
                    )
                    for word in product("AB", repeat=6)
                }
        records.append(arms)
        reversal.append(pulses)
    return records, reversal


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    records = run(5)
    assert records == run(9)
    for name, result in zip(("books", "reversals"), records, strict=True):
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print("All paid drives and cuts reproduced at both collars.")
