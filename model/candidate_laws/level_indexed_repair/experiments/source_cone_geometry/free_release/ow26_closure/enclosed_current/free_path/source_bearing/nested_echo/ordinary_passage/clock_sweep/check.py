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
    training = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    for name, arm in (("35/1", "early"), ("35/2", "passage"), ("18/4", "late")):
        assert records[name] == training[arm]
    baseline = READ["decode"](training["blank"], stock, roster)[0][9]
    original = READ["route"](9, baseline)
    unique = preserved = repeated_links = 0
    for name, (home, prefix) in arms.items():
        rec = records[name]
        assert rec["grants"] == {"9": [[0, 1]], str(home): [[len(prefix), 1]]}
        words = bytes.fromhex(rec["books"][str(home)])
        assert words[:len(prefix)] == bytes(prefix)
        paths, ambiguous, sent, received = READ["decode"](rec, stock, roster)
        assert paths.keys() == {9, home} and sent.keys() == received.keys()
        if not ambiguous:
            unique += 1
            if READ["route"](9, paths[9]) == original:
                preserved += 1
                pilot_edges = {(u, v) for u, v, _ in paths[home]}
                repeated_links += {(35, 18), (18, 35)} <= pilot_edges
        balances = stock.copy()
        balances[9] += 1
        balances[home] += 1
        for u, v, _ in sent:
            assert v != sink
            balances[u] -= 1
            balances[v] += 1
        assert min(balances.values()) >= 0 and max(balances.values()) == 1
    assert (unique, preserved, repeated_links) == (23, 19, 16)
    print(preserved, "arms preserve the uniquely identified full science flight.",
          repeated_links, "of them send the pilot through the 35–18 link in both directions.")
    print(len(arms), "cuts verified on full books; every working balance clears.",
          unique, "arms admit unique grant continuations.")


if __name__ == "__main__":
    main()
