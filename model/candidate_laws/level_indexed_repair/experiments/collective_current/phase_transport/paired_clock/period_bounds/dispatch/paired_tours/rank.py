"""Separate a time of intake from an ordering of two marks within it."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "double.py"))
N, W, P, Z = D["CREW"]


def check():
    row, _, ledger = D["baseline"]()
    sites = D["changes"](ledger)
    expected = {(x, r): (donor, j-1) for x, r, donor, j in sites.values()}
    # Count the subsequent N issues, never service indices.
    count, credit = Counter(), 1
    for op in bytes.fromhex(row["words"][str(N)]):
        if op >= 3:
            credit += 1
        else:
            count[credit] += 1
    outcomes = {}
    for file, priority in (("ordinary", (W, Z, P)), ("flipped", (P, Z, W))):
        readings = json.loads((HERE / (file + ".json")).read_text())
        assert len(readings) == len(expected) == 64
        result = {}
        for x, r, donor, m, codes, received, upper, ack in readings:
            assert (donor, m) == expected[x, r] and count[m] == 2
            assert (upper, ack) == (m+2, r)
            # Hypothesis before opening the N payer and mark columns.
            before = int(priority.index(donor) < priority.index(x))
            prediction = m + 1 + before
            payers = [priority[k-3] for k in codes]
            assert len(codes) == 2 and all(3 <= k < 6 for k in codes)
            assert set(payers) == {x, donor}
            assert received == ([r-3, r] if before else [r, r])
            assert prediction == m + 1 + payers.index(x) == m + 1 + received.index(r)
            assert prediction - before == m + 1
            result[x, r] = prediction
        assert result.keys() == expected.keys()
        outcomes[file] = result
    a, b = outcomes.values()
    assert a[P, 8300] == 9545 and b[P, 8300] == 9544
    assert Counter(a[k] - b[k] for k in a) == {-1: 32, 1: 32}
    return len(a)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(), "paired intake positions, every ranking reversed")
