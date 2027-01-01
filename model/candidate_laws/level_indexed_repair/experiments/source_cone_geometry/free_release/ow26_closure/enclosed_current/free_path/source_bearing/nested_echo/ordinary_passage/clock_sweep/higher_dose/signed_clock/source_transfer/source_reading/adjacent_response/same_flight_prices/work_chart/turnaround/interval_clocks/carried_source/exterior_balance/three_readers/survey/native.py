"""Run a free probe and a second free admission with no intervening edits."""
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent/"census_native.py"))
N = C["N"]
READERS = C["T"]["READERS"]


def run(bank, buyer, reverse, roster):
    trial = N["reserve"](bank, {buyer: 1})
    opening = trial.credit+trial.debit
    ticket = N["admit"](trial, buyer, 1)
    rows = {str(h): [] for h in READERS}
    while not trial.settled:
        before = [int(trial.credit[h]) for h in READERS]
        trial.advance(limit=1, reverse=reverse)
        for h, credit in zip(READERS, before):
            if trial.credit[h] != credit:
                assert trial.credit[h] == credit+1
                rows[str(h)].append([credit+1, *map(int, trial.known[h])])
    books = N["words"](trial, opening)
    for key, word in books.items():
        h = int(key)
        assert max(bytes.fromhex(word)) < 6
        roster[key] = [trial.near[h].tolist(), trial.priority[h].tolist()]
    return trial, dict(purchase=ticket, books=books, readings=rows)


def collect():
    data, roster = {}, {}
    plain = C["load"]("census.json.gz")["trials"]

    def follow(bank, label, arm, reverse):
        if label != "at25":
            return
        cases = {}
        for buyer in (0, 3, 5, 25):
            probe, old = run(bank, buyer, reverse, roster)
            assert old == C["plain"](plain[arm][str(buyer)])
            cases[str(buyer)] = {str(u): run(probe, u, reverse, roster)[1] for u in (7, 52)}
        assert data.setdefault(arm, cases) == cases

    assert N["collect"](reporter=25, follow=follow) == C["load"]("../books.json.gz")
    assert data["original"] == data["replaced"]
    return json.dumps(dict(trials=data, roster=roster), sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the evidence once.")
    raw = collect()
    target = HERE/"closings.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Both ordinary service orders agree on all 24 closures and all earlier payments.")
