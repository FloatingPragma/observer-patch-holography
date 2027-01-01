"""Measure new local dates and reports after early retention or delayed replacement."""
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE/"native.py"))
N, C = LAB["N"], LAB["C"]
load = C["load"]


def purchase(bank, buyer, reverse, roster, bit=0):
    trial = N["reserve"](bank, {buyer: 1})
    if bit:
        trial.mask[buyer] |= bit
    start = trial.credit + trial.debit
    ticket = N["admit"](trial, buyer, 1)
    payer = buyer
    marks = []
    while not trial.settled:
        k = int(trial.debit[payer])
        v = int(trial.near[payer, trial.hand[payer]])
        trial.advance(limit=1, reverse=reverse)
        if trial.debit[payer] == k:
            continue
        assert trial.debit[payer] == k+1
        if v == trial.a.sink:
            trial.advance(reverse=reverse)
            break
        marks.append([v, int(trial.credit[v]), *map(int, trial.known[v])])
        payer = v
    words = N["words"](trial, start)
    for key in words:
        h = int(key)
        roster[key] = [trial.near[h].tolist(), trial.priority[h].tolist()]
    return trial, dict(purchase=ticket, books=words, arrivals=marks)


def train(bank, bit, reverse, roster):
    rows = []
    for j in range(32):
        bank, case = purchase(bank, 12, reverse, roster, bit if j == 0 else 0)
        rows.append(case)
    return rows


def unlabel(case):
    return dict(case, books={k: bytes(x & 7 for x in bytes.fromhex(w)).hex()
                             for k, w in case["books"].items()})


def collect():
    original = load("../books.json.gz")
    census = load("census.json.gz")["trials"]
    held = load("survey/held.json.gz")
    roster, roots, results = {}, {}, {}

    def follow(bank, label, arm, reverse):
        if label != "at25" or arm == "replaced":
            return
        source = original["cuts"][label][arm]
        meter = source["meters"][2]
        assert meter["feeder"] == 12
        date = meter["purchases"][0][1]
        word = bank.words(12)[date:date+13].tobytes()
        assert word.hex() == meter["books"]["12"]
        index, = (i for i, x in enumerate(word) if x >= 3)
        assert index in (6, 9)
        bit = 1 if index == 6 else 2
        if arm == "parked":
            bank, old = LAB["run"](bank, 25, reverse, roster)
            assert old == C["plain"](census[arm]["25"])
            ref = held["trials"][arm]["25"]["0"]
        else:
            ref = C["plain"](census[arm]["0"])
        bank, match = LAB["run"](bank, 0, reverse, roster)
        assert match == ref
        # Audit transition inputs. Old pages and purchase dates are retained.
        assert bank.settled and not bank.mask.any()
        for field in ("stock", "hand", "credit", "debit", "sent", "known", "page",
                      "offer", "ack", "direct", "first", "near", "priority"):
            actual = getattr(bank, field)
            if field == "stock":
                # One additional parked unit remains with the collector.
                balance = int(actual[bank.a.sink]) - int(arm == "parked")
                assert roots.setdefault("collector", balance) == balance
                actual = actual[:bank.a.sink]
            assert np.array_equal(roots.setdefault(field, actual.copy()), actual), field
        assert roots.setdefault("lane", int(bank.progress[0]) % 2) == bank.progress[0] % 2
        assert roots.setdefault("idle", int(bank.progress[1])) == bank.progress[1]
        trials = {key: purchase(bank, int(key), reverse, roster)[1] for key in census[arm]}
        blank = train(bank, 0, reverse, roster)
        marked = train(bank, bit, reverse, roster)
        assert [unlabel(c) for c in marked] == blank
        assert results.setdefault("trials", trials) == trials
        assert results.setdefault("blank", blank) == blank
        assert results.setdefault(arm, marked) == marked
        print(arm, reverse, len(trials), "single releases and two trains")

    assert N["collect"](reporter=25, follow=follow) == original
    assert set(results) == {"original", "parked", "trials", "blank"}
    return json.dumps(dict(roster=roster, **results), sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes new evidence once.")
    data = collect()
    path = HERE/"restore.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("All new payment dates, doors and live reports agree.")
