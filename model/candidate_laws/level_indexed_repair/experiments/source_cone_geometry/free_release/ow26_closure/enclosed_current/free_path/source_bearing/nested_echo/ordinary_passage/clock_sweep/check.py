"""Verify each triggering cut, funding identity, paired tickets and clearance from observer books."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE / "protocol.py"))
READ = run_path(str(HERE.parent / "read.py"))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    arms = PREP["cases"]()
    stock, _, roster, sink, _ = PREP["PREP"]["survey"]()
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert records.keys() == arms.keys()
    unique = 0
    for name, (home, prefix) in arms.items():
        rec = records[name]
        assert rec["grants"] == {"9": [[0, 1]], str(home): [[len(prefix), 1]]}
        words = bytes.fromhex(rec["books"][str(home)])
        assert words[:len(prefix)] == bytes(prefix)
        paths, ambiguous, sent, received = READ["decode"](rec, stock, roster)
        assert paths.keys() == {9, home} and sent.keys() == received.keys()
        unique += int(not ambiguous)
        balances = stock.copy()
        balances[9] += 1
        balances[home] += 1
        for u, v, _ in sent:
            assert v != sink
            balances[u] -= 1
            balances[v] += 1
        assert min(balances.values()) >= 0 and max(balances.values()) == 1
    print(len(arms), "cuts verified on full books; every working balance clears.",
          unique, "arms admit unique grant continuations.")


if __name__ == "__main__":
    main()
