"""Test the new marks and six exact signed sums, without a numerical solver."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "compare.py"))
R, S = TEST["R"], TEST["S"]
EXPECTED = {"A": (80, 82), "0": (78, 81), "5": (79, 81), "14": (76, 81), "B": (78, 80)}
RATIOS = {"A": 39, "0": 27, "5": 28, "14": 31, "B": 37, "lower": 34}


def archive(name, digest):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def exact(key, signed, rc, payments):
    # A directed delay enters positively, its sending date negatively.
    net = Counter()
    delay = Counter()
    total = 0
    unit = signed["denominator"]
    assert unit > 0
    for weight, u, i, v, j in signed["edges"]:
        assert weight and (rc[u, i], rc[v, j]) in payments
        total += abs(weight)
        net[u, i] -= weight
        net[v, j] += weight
        delay[u, v] += weight
    assert not any(delay.values())
    n = RATIOS[key]
    target = {(110, 28): -1, (110, 29): 1, (110, 21): n, (110, 22): -n}
    if key == "B":
        target.update({(3, 161): -1, (3, 162): 1})
    if key == "lower":
        target.update({(1, 25): 1, (1, 26): -1, (2, 32): 1, (2, 33): -1})
    assert net == Counter({p: unit * q for p, q in target.items()})
    assert total < 2600 * unit


def panel(record, reference, reverse, buyer):
    w, row = reference
    roster = {int(u): v for u, v in row["roster"].items()}
    start = row["start"].copy()
    for u, (doors, inputs, opening) in record["extra"].items():
        assert int(u) not in roster and start.get(u, opening) == opening
        roster[int(u)] = [doors, inputs]
        start[u] = opening
    if reverse:
        roster[27] = [roster[27][0], roster[27][1][::-1]]
    funds = dict.fromkeys(TEST["BUYERS"], 7)
    funds[14] += 1
    funds[46] -= 1
    if buyer.isdigit():
        funds[int(buyer)] += 1
    trial = dict(record, opening={v: start[v][2:] for v in record["words"]})
    books = S["settle"](roster, row["sink"], trial, funds)
    words = {v: S["answer"](v, t, roster) for v, t in books.items()}
    # Check all previously seen books, including directed order.
    assert all(w[v] == t for v, t in words.items() if v != 27 or not reverse)
    assert set(w) == set(words)
    return words, row | {"start": start}


def retention(cases):
    """Predict the preparation with a retained register and the current mark."""
    front = {k: t["front"]["110"] for k, t in cases.items()}
    # Prefixes include every post-opening receipt through credit n.
    assert front["0"][:14] == front["B"][:14]
    assert len({tuple(t[:14]) for t in front.values()}) == 4
    assert len({tuple(t[:15]) for t in front.values()}) == 5
    assert all(t[17:] == [93] * 3 for t in front.values())
    assert {k: t[16] for k, t in front.items()} == {
        "A": 84,
        "0": 82,
        "5": 87,
        "14": 87,
        "B": 87,
    }
    for n in range(26, 32):
        current = {k: t[n - 12] for k, t in front.items()}
        for d in range(1, 6):
            cap = sum(min(d, size) for size in Counter(current.values()).values())
            assert cap == (2 + min(d, 3) if n < 29 else d)
            # One encoding selected using the pair at 25,26. For d<=3 first
            # give the two colliding triples distinct codes as far as possible.
            names = ("0", "5", "14", "B", "A")
            assign = {k: i % d for i, k in enumerate(names)}
            assert len({(current[k], assign[k]) for k in names}) == cap


def main():
    samples = list(R["H"]["panels"]())
    old = {"A": samples[2], "B": samples[3]}
    old.update({str(v): p for v, p in TEST["extra"](old["A"])})
    sums = archive(
        "sums", "02538619c3c4eb8e3ebb4b4974a66794b18e2238f6ae652121ecfcabe7548460"
    )
    records = archive(
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    assert set(records) == {"0", "1"} and len(set(EXPECTED.values())) == 5
    assert len({x for x, y in EXPECTED.values()}) == 4
    for mode, cases in records.items():
        assert set(cases) == set(old) == set(EXPECTED)
        retention(cases)
        for key, record in cases.items():
            reverse = mode == "1"
            current = panel(record, old[key], reverse, key)
            if key in ("A", "B"):
                assert (
                    current[0] == samples[(2 if key == "A" else 3) + 4 * int(mode)][0]
                )
            elif reverse:
                TEST["compare"](current, key, old["A"])
            pred, _, rc, edges = TEST["register"](current)
            # All twenty receipts at 110 are isolated closes.
            words, row = current
            assert row["start"]["75"][0] == 40 and row["start"]["110"][0] == 11
            marks = record["front"]["110"]
            assert len(marks) == 20
            for n, seen in enumerate(marks, 12):
                past = R["reached"](pred, rc[110, n])
                count = sum(words[u][i][0] for u, i in past if u == 75)
                assert max(0, seen - 40) == count
            assert tuple(marks[13:15]) == EXPECTED[key]
            exact(key, sums[key], rc, set(edges))
            if key == "B":
                exact("lower", sums["lower"], rc, set(edges))
        print("Priority", mode, "all five marks and six signed identities agree.")
    print("Each sum has absolute weight below 2600. No prices transferred.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
