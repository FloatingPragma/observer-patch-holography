"""Cross-check every ordered relocation on the native repair, without predicting its path."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "move.py"))
S = M["S"]
C = run_path(str(HERE / "source_check.py"))


def audit(bank, reverse):
    source = json.loads(gzip.decompress((S["OLD"] / "books.json.gz").read_bytes()))["source"]
    panel = [u for u in range(bank.a.sink)
             if bank.a.active[u] and bank.credit[u]+bank.debit[u] and str(u) not in source]
    assert len(panel) == 146
    chart = {u: [[int(v) if v != bank.a.sink else -1 for v in bank.near[u]],
                 bank.priority[u].tolist()] for u in range(bank.a.sink)}
    route = C["R"]["follow"](chart, source, 27)
    patterns = {tuple(C[k]): k for k in ("EARLY", "MATCH", "LATE")}
    results = Counter()
    digest = sha256()
    matches = []
    for origin, dest in permutations(panel, 2):
        moved, row = M["prepare"](bank, origin, dest, 2, reverse)
        if row["restored"] and set(row["setup"]).isdisjoint(source):
            reference = M["release"](*M["prepare"](bank, origin, dest, 1, reverse), 1, reverse)
            assert reference["setup"] == row["setup"] and reference["books"] == source
            row = M["release"](moved, row, 2, reverse)
            books = row["books"]
            word = tuple(C["entries"](chart, books, 12)[:6])
            label = patterns.get(word, "OTHER")
            retained = C["preserve"](C["tickets"](chart, books), route)
            results[label, retained] += 1
            if label == "MATCH":
                matches.append((origin, dest, retained))
        digest.update(json.dumps(row, sort_keys=True, separators=(",", ":")).encode()+b"\n")
    print(sum(results.values()), results, matches, digest.hexdigest(), flush=True)
    return results, matches, digest.hexdigest()


def main():
    first, second = [audit(bank, reverse) for bank, reverse in S["openings"]()]
    assert first == second
    results, matches, digest = first
    assert digest == "84a09029af60bdec5e31c43ba19a73d01a72077e9f0c1a44d6e17e21129153b3"
    assert sum(results.values()) == 783
    assert matches == [(31, 69, 32)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
