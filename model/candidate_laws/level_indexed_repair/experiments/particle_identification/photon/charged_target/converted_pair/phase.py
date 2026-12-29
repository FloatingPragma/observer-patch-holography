"""Read a five-worker periodic probe at one receiver on actual optical cuts."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DRIVE = run_path(str(HERE / "drive.py"))
LAB, EXP, JOINT = (DRIVE[k] for k in ("LAB", "EXP", "JOINT"))
Y, V, M, C, Z, A, N = (DRIVE[k] for k in ("Y", "V", "M", "C", "Z", "A", "N"))
PATH = (Y, V, M, C, Z)
P, K = 32674317, 32674318
WARM, PERIOD = 21, 144


def clear(bank, workers):
    while True:
        paid = False
        for u in workers:
            while LAB["ATTEMPT"](bank, u):
                paid = True
        if not paid:
            return


def readout(cut, ids, extra=(), *, path=PATH, pattern=(Y,), warm=WARM, period=PERIOD):
    workers = [ids[u] for u in path]
    pilot, receiver = ids[K], ids[P]
    shots = warm + 2 * period
    extra = [ids[u] for u in extra]
    budget = Counter(workers + extra)
    schedule = [ids[pattern[i % len(pattern)]] for i in range(shots)]
    budget.update(schedule)
    budget[pilot] += 3 * shots + 1
    bank = LAB["reserve"](cut, budget)
    LAB["admit"](bank, workers + extra + [pilot], limit=0)
    clear(bank, workers)
    start = len(bank.words(receiver))
    for source in schedule:
        LAB["admit"](bank, [source], limit=0)
        clear(bank, workers)
        LAB["admit"](bank, [pilot] * 3, limit=0)
        for _ in range(3):
            assert LAB["ATTEMPT"](bank, pilot)
    return bank.words(receiver)[start:].tobytes().hex()


def trial(width, turn, case, data):
    start, ids, before, prefix, _ = DRIVE["prepare"](width, turn, case, "V-first")
    key = f"{turn}/{case}"
    data["flights"][key] = prefix
    data["baselines"][key] = readout(start, ids)
    if turn == 1 and case == "blank":
        for u in PATH:
            doses = (1, 2, 4, 6, 8, 12, 55, 143) if u in (Y, Z) else (1,)
            for n in doses:
                data["standards"][f"{u}/{n}"] = readout(start, ids, [u] * n)
    for a, n in ((3, 0), (0, 5), (3, 5)):
        funds = [ids[A]] * a + [ids[N]] * n
        bank = LAB["reserve"](start, funds)
        LAB["admit"](bank, funds, limit=0)
        cuts = {}
        while not bank.settled:
            bank.advance(limit=1)
            tags = []
            for u in (Y, Z):
                receipt = int(bank.credit[ids[u]])
                tag = f"{u}/{receipt}"
                if receipt in (1, 2) and tag not in cuts:
                    assert not bank.debit[ids[u]]
                    tags.append(tag)
            if bank.settled:
                tags.append("final")
            if tags:
                row = {
                    "prices": {u: EXP["assay"](bank, ids, u) for u in PATH},
                    "books": JOINT["words_since"](bank, ids, before),
                    "receiver": readout(bank, ids),
                }
                cuts.update(dict.fromkeys(tags, row))
        data["trials"][f"{key}/{a}/{n}"] = cuts
    data["prices"][key] = {u: EXP["assay"](start, ids, u) for u in PATH}


def take(width):
    data = {k: {} for k in ("flights", "baselines", "prices", "standards", "trials")}
    for turn in (1, -1):
        for case in ("flight", "blank", "last"):
            trial(width, turn, case, data)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "phase.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("All phase books and controls agree on both collars.")
