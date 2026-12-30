"""Reconstruct bids, directed margins and the locally clocked interruption from tickets."""
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
MODES = {"pass", "clock_release", "park", "early", "one", "loan"}


def archive(file):
    with gzip.open(file, "rt") as h:
        return json.load(h)


def windows(word, clock):
    """First incoming word, end of intake, and end of its closing outgoing burst."""
    groups = []
    i = 0
    while i < len(word):
        start = i
        while i < len(word) and word[i] >= 3:
            i += 1
        middle = i
        while i < len(word) and word[i] < 3:
            i += 1
        if clock in word[start:middle] and i > middle:
            assert word[start:middle].count(clock) == 1
            groups.append((start, middle, i))
    return groups


def bilateral(row, owner, book):
    near, incoming = row["near"], row["priority"]
    u = str(owner)
    words = bytes.fromhex(book[u])
    for k, v in enumerate(near[u]):
        other = bytes.fromhex(book[str(v)])
        assert other.count(3+incoming[str(v)].index(owner)) == words.count(k)
    for k, v in enumerate(incoming[u]):
        other = bytes.fromhex(book[str(v)])
        assert other.count(near[str(v)].index(owner)) == words.count(3+k)
    return words


def basket(row, u, jobs, holdings, hand, earlier_issues):
    tape = bilateral(row, u, jobs["books"])
    assert Counter(tape) == {0: 4, 1: 4, 2: 4}
    assert len(jobs["bids"]) == 12
    paid = 0
    left = holdings
    for i, (op, bid) in enumerate(zip(tape, jobs["bids"], strict=True)):
        assert op == (hand + earlier_issues + i) % 3
        assert bid == int(left <= 1)
        left += bid - 1
        paid += bid
    assert left == 1
    return paid


def audit(results, reference, reverse, delay):
    blank, science = [results[f"{reverse}/{delay}/{arm}"] for arm in ("blank", "both")]
    ids, clocks = blank["ids"], blank["clocks"]
    assert ids == [64157, 62751, 62737] and clocks == [64132, 62748, 63112]
    assert science["clocks"] == clocks and science["ids"] == ids
    dates = [2+j*2+delay for j in range(3)]
    baselines, paid_all, signals = {}, {}, {}
    for arm, row in (("blank", blank), ("both", science)):
        assert row["hands"] == blank["hands"] and row["stock"] == blank["stock"]
        orig = reference[f"202/44/{reverse}/{delay}"][arm]
        assert row["early"] == orig["early"]
        assert set(row["panels"]) == MODES
        for mode, panel in row["panels"].items():
            gate = panel["gate"]
            if mode == "pass":
                assert panel["at_clearance"]["books"] == orig["books"]
            for j, (u, clock, date) in enumerate(zip(ids, clocks, dates, strict=True)):
                word = bilateral(row, u, panel["books"])
                assert all(x < 6 for x in word)
                slot = 3 + row["priority"][str(u)].index(clock)
                intervals = windows(word, slot)
                assert len(intervals) >= 10
                signs = [len(word[a:b]) - 2 for a, b, _ in intervals[:10]]
                assert all(len(set(word[a:b])) == b-a for a,b,_ in intervals[:10])
                signals[arm, mode, j] = signs
                if mode == "pass":
                    assert orig["books"][str(u)].startswith(word.hex())
                    assert signs[:9] == OLD["forecast"](0, arm, j, delay)[:9]
                    for tick in (date-1, date, date+1):
                        booking = panel["prices"][f"{u}/{tick}"]
                        cut = intervals[tick-1][1]
                        assert booking["cut"] == cut
                        delta = sum(1 if op >= 3 else -1 for op in word[:cut])
                        issued = sum(op < 3 for op in word[:cut])
                        payment = basket(row, u, booking["jobs"], row["stock"][j]+delta,
                                         row["hands"][j], issued)
                        paid_all[arm, j, tick-date] = payment
                    # One continuous, unprobed history, including intervening
                    # companion-only intakes. Each directed door checked.
                    a, _, _ = intervals[date-1]
                    _, _, b = intervals[date]
                    account = Counter(word[a:b])
                    assert sum(account[i] for i in range(3)) == sum(account[i] for i in range(3,6)) == 5
                    assert baselines.setdefault(j, account) == account
                if mode in ("pass", "clock_release"):
                    final = panel["at_clearance"]
                    terminal = bilateral(row, u, final["books"])
                    assert final["payments"] == orig["total"]
                    assert Counter(terminal) == Counter(bytes.fromhex(orig["books"][str(u)]))
                if j == 1:
                    k = date-1 if mode != "early" else date-2
                    a, b, _ = intervals[k]
                    assert gate["cut"] == b and gate["wave"] == "".join(map(str, word[a:b]))
                    stock = row["stock"][j] + sum(1 if w >= 3 else -1 for w in word[:b])
                    assert gate["funded"] == int(mode == "loan")
                    assert gate["available"] == min(3, stock - 1 + gate["funded"])
                    assert gate["after"]-b == min(gate["available"], gate["limit"])
                    assert all(w<3 for w in word[b:gate["after"]])
                    if mode == "clock_release" and arm == "both":
                        n, cut = gate["release"]
                        assert n == date+1 and cut == gate["after"]+1
                        assert word[cut-1] == slot and word[cut] < 3
                        assert [row["near"][str(u)][i] for i in (*word[b:b+2],word[cut])] == [62748,62744,62746]
                    else:
                        assert "release" not in gate
        assert len(row["panels"]["pass"]["prices"]) == 9
    for j in range(3):
        assert [paid_all["blank", j, k] for k in (-1,0,1)] == [10,10,10]
        assert [paid_all["both", j, k] for k in (-1,0,1)] == [10,9,11]
    for mode in ("park", "clock_release", "early"):
        assert blank["panels"][mode]["books"] == blank["panels"]["pass"]["books"]
    assert science["panels"]["early"]["books"] == science["panels"]["pass"]["books"]
    for mode in ("park", "clock_release", "one"):
        assert science["panels"][mode]["books"][str(ids[2])] == blank["panels"]["pass"]["books"][str(ids[2])]
        assert signals["both", mode, 0][:dates[0]+1] == signals["both", "pass", 0][:dates[0]+1]
    for arm in ("blank", "both"):
        only_crest = [0]*10
        only_crest[dates[2]-1] = 1
        assert signals[arm, "loan", 2] == only_crest
    assert blank["panels"]["loan"]["books"][str(ids[2])] == science["panels"]["loan"]["books"][str(ids[2])]
    # The strict one-job gate also changes the blank's local issued word
    # count on the appointment, although its distant signed reader stays quiet.
    assert blank["panels"]["one"]["gate"]["after"]-blank["panels"]["one"]["gate"]["cut"] == 1
    target = str(ids[2])
    full = [bytes.fromhex(row["panels"][mode]["at_clearance"]["books"][target])
            for row, mode in ((blank, "pass"), (science, "clock_release"))]
    assert len(full[0]) == len(full[1])
    end_of_agreement = next(i for i,(x,y) in enumerate(zip(*full)) if x != y)
    slot = 3 + blank["priority"][target].index(clocks[-1])
    assert end_of_agreement == 278 and full[0][:end_of_agreement].count(slot) == 46
    return len(bytes.fromhex(science["panels"]["clock_release"]["books"][str(ids[2])]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = archive(HERE / "receipts.json.gz")
    old = archive(HERE.parent / "wider.json.gz")
    n = 0
    for reverse in (0,1):
        for delay in (0,1):
            span = audit(data, old, reverse, delay)
            for arm in ("both", "blank"):
                purchases = data[f"{reverse}/{delay}/{arm}"]["panels"]["pass"]["prices"]
                n += sum(len(x["jobs"]["bids"]) for x in purchases.values())
            print("Window", 51 if reverse else 47, "launch delay", delay,
                  "prices 10,9,11 vs 10,10,10; downstream matched blank through", span, "words.")
    deck = json.loads((HERE / "replay.json").read_text())
    assert (deck["id"], deck["rows"]) == ("capturing-the-passing-crest", ["OW-03","OW-04","OW-30"])
    assert [[v["value"] for v in f["values"]] for f in deck["frames"]] == [
        ["9 / 10 / 11", str(n)], ["+1, −1 / 0, 0", "278"], ["5 / 5", "+1, 0"]]
    assert all((HERE / f["evidence"]).is_file() for f in deck["frames"])
