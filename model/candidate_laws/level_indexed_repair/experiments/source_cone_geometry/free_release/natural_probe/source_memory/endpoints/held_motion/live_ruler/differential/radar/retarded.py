"""Find the first response after the same signed input to an empty or occupied 276."""

import gzip
import json
from pathlib import Path
from runpy import run_path

SOURCE = Path(__file__).resolve().parents[5]
flight = run_path(str(SOURCE / "read.py"))["flight"]


def check():
    with gzip.open(SOURCE / "late.json.gz") as f:
        row = json.load(f)["2"]
    issuer, target, sink = row["source"], row["target"], row["sink"]
    assert (issuer, target) == (268, 276)
    # The verified budgets are [0,1,2] for the vacancy and [0,1] for direct.
    assert row["bids"][:2] == [
        [[], [], [276, 250, 283, 252]],
        [[], [276, 250, 283, 252]],
    ]
    blank = row["formation"]
    direct = row["probes"][str(issuer)][0]
    chart = {int(h): entries for h, entries in row["chart"].items()}
    empty_path, stop = flight(blank, issuer, chart, sink)
    full_path, end = flight(direct, issuer, chart, sink)
    assert (stop, end) == (276, sink)
    assert len(empty_path) == 860 and full_path[:860] == empty_path
    assert full_path[859:862] == [(283, 0, 276), (276, 2, 283), (283, 1, 286)]
    assert all(direct[h].startswith(tape) for h, tape in blank.items())
    assert bytes.fromhex(blank["276"]) == bytes([251])
    assert bytes.fromhex(direct["276"])[:2] == bytes([251, 250])
    at_276 = row["opening"]["276"][1] + 1
    old_283 = bytes.fromhex(blank["283"])
    new_283 = bytes.fromhex(direct["283"])
    assert new_283[len(old_283)] == 252
    at_283 = row["opening"]["283"][1] + sum(w % 8 >= 3 for w in old_283) + 1
    assert (at_276, at_283) == (970, 1462)
    print(
        "Both arms: 283 to 276 on 276 credit 970. Only direct: 276 to 283 on 283 credit 1462."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
