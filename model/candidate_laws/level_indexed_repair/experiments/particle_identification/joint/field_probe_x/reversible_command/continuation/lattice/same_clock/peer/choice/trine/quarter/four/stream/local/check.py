"""Derive the local forecasts first. Only then open the comparison books."""

from gzip import decompress
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
AUDIT = run_path(str(HERE / "audit.py"))
P = AUDIT["P"]
H, N = P["H"], P["N"]
DETECT = run_path(str(HERE.parent / "forecast/check.py"))
DIGESTS = {
    "books.json.gz": "22c5934019047ef1b7786d8f1ecc51499a52e729b23475ea77abac010c618f48",
    "challenge.json.gz": "9026e5c27fae781b7cc7f52b6cb2b003bba3894dde856819d582ab92f78f2b89",
    "forecast.json": "c1190e56618492591b80a19131e04f777c53987fd0721023f9c70eb8e115375a",
}


def read(name):
    data = (HERE / name).read_bytes()
    if name.endswith(".gz"):
        data = decompress(data)
    assert sha256(data).hexdigest() == DIGESTS[name]
    return json.loads(data)


def detector():
    native, _ = run_path(str(HERE.parents[1] / "read.py"))["archive"]()
    fixed = DETECT["table"](native, 1, 0)
    answers = [(u, *DETECT["products"]((u, v, t))) for u, v, t in fixed]
    for w, a in enumerate(answers):
        assert a == answers[w ^ 256]
        assert a[:4] == answers[w ^ 128][:4]
        assert a[1] == int(not 32 <= w % 128 < 64)
        assert (a[4] != answers[w ^ 128][4]) == (w % 128 < 96)
        assert (a[5] != answers[w ^ 128][5]) == (w % 128 < 96)
    return answers


def minimum():
    # Equal total paid into the 21 passive workers. Every grant must have arrived.
    counts = []
    for n in (1, 2, 3):
        sums = {}
        count = 0
        for offer in combinations_with_replacement(range(21), n):
            s = sum(H[i] for i in offer) % (N // 2)
            count += sums.get((s + N // 4) % (N // 2), 0)
            sums[s] = sums.get(s, 0) + 1
        counts.append(count)
    assert counts == [0, 0, 9]
    assert [sum(H[i] for i in o) % N for o in P["OFFERS"].values()][:2] == [
        71526,
        464742,
    ]


def exposure(row, book, key, info, answers):
    offer = P["OFFERS"][key]
    original, later = AUDIT["phases"](row, book, offer)
    shift = (sum(H[i] for i in offer) + H[0] * P["LAG"]) % N
    assert shift == dict(A=N // 2, B=N // 4, C=233351)[key]
    assert len(original) == len(later) == 128

    def word(s):
        return (s >> (10 if s & 1 else 1)) & 511

    diff = [0] * 6
    changed = []
    for i, (a, b) in enumerate(zip(original, later, strict=True), P["START"]):
        assert a == (info["offset"] + H[0] * i) % N and b == (a + shift) % N
        x, y = answers[word(a)], answers[word(b)]
        for j in range(6):
            diff[j] += int(x[j] != y[j])
        if x[4] != y[4]:
            changed.append(i)
        if key == "B":
            assert (x[4] != y[4]) == bool((a & 1) and word(a) % 128 < 96)
    if key == "A":
        assert not any(diff)
    elif key == "B":
        assert diff[:4] == [0] * 4 and diff[4] == diff[5] > 0
    else:
        assert diff[0] and diff[1]
    return diff, changed[:1]


def visible(row, frozen):
    # Discard all other books, every first door and the seed.
    # Stop at 0's first issue sealing the 512th intake.
    public = {k: row[k] for k in ("ids", "near", "sink")}
    public["order"] = [row["order"][0]]
    if frozen:
        public["words"] = [frozen["prefix"]]
        return public, frozen["feeder"]
    w = bytes.fromhex(row["trials"]["A"]["words"][0])
    slot = row["order"][0].index(7) + 3
    count = 0
    for j, v in enumerate(w, 1):
        count += v == slot
        if count == 512 and v < 3:
            public["words"] = [w[:j].hex()]
            return public, row["first"][21]
    raise ValueError("Missing 512th intake")


def replay(row, answers, frozen=None):
    public, feeder = visible(row, frozen)
    info, options, prices = P["forecast"](public, feeder)
    assert len(public["words"][0]) == 2 * info["through_entry"]
    cuts = {
        a + b: P["distinguish"](options[a], options[b])
        for a, b in combinations(options, 2)
    }
    assert all(c is not None for c in cuts.values())
    assert all(len(v) == 1 for v in prices.values())
    if frozen:
        assert (
            info["offset"] == frozen["offset"]
            and info["identified_entry"] == frozen["first_entry"]
        )
        assert list(map(len, info["hands"])) == frozen["hands"]
        assert cuts == frozen["distinguish"]
        assert {
            k: sorted(sha256(x).hexdigest() for x in v) for k, v in options.items()
        } == frozen["continuations"]
        assert (
            json.loads(json.dumps({k: sorted(v) for k, v in prices.items()}))
            == frozen["prices"]
        )

    AUDIT["admissible"](AUDIT["network"](row)[0])
    assert row["first"][21] == feeder
    assert tuple(row["first"][:21]) in P["possibilities"](info)
    measured = {}
    readings = {}
    assert set(row["trials"]) == set(options)
    for key, book in row["trials"].items():
        w = bytes.fromhex(book["words"][0])
        assert w.hex().startswith(public["words"][0])
        assert [k for k, v in options.items() if any(w.startswith(t) for t in v)] == [
            key
        ]
        measured[key] = w
        result = AUDIT["prices"](row, book, P["OFFERS"][key])
        assert prices[key] == {result}
        readings[key] = exposure(row, book, key, info, answers)
    differences = {}
    for key, deadline in cuts.items():
        a, b = map(measured.get, key)
        differences[key] = next(i for i, (u, v) in enumerate(zip(a, b), 1) if u != v)
        assert differences[key] <= deadline
    if frozen:
        assert differences == cuts
        assert all(len(v) == 1 for v in options.values())
        assert {k: len(next(iter(v))) for k, v in options.items()} == {
            "A": 65978,
            "B": 65980,
            "C": 65978,
        }
        assert readings["B"] == ([0, 0, 0, 0, 48, 48], [513])
    print(
        row["level"],
        row["reverse_priority"],
        "entry bounds",
        cuts,
        "measured",
        differences,
        readings,
        flush=True,
    )
    return info, cuts, differences, readings


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    minimum()
    answers = detector()
    frozen = read("forecast.json")
    challenge = replay(read("challenge.json.gz"), answers, frozen)
    rows = read("books.json.gz")
    assert [(r["level"], r["reverse_priority"]) for r in rows] == [
        (n, p) for n in (2, 202) for p in (False, True)
    ]
    for row in rows:
        _, _, _, signals = replay(row, answers)
        assert signals["B"] == (
            [0, 0, 0, 0, 48, 48],
            [514 if row["level"] == 2 else 513],
        )
    return challenge


if __name__ == "__main__":
    main()
