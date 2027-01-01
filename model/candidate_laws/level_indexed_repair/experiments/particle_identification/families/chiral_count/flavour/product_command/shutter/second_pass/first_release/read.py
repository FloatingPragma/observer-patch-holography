"""Check the donor, witness and catcher records without running the simulator."""

import gzip
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
contacts = run_path(str(HERE.parents[1] / "read.py"))["contacts"]
OLD = "8841d4d9d480faad690904990ccdf59dbadfd94a7b6207ffd2d39cf769018e21"
NEW = "e82f2ded6820caaf9046bb5098490b2547ce9523e2c318bda05cc08431a07f8e"
T, W = "33363974", "33363992"
DONORS = [33363971, 33363973, 33363969]


def archive(directory, digest):
    raw = gzip.decompress((directory / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def tape(panel, home):
    return bytes.fromhex(panel["words"][str(home)])


def receipt_trace(panel, old):
    """Decode payer identities once the catcher has recorded its first four credits."""
    first = tape(old["ready"], T)
    assert len(first) == 7 and sum(x % 8 >= 3 for x in first) == 4
    word = tape(panel, T)
    assert word.startswith(first) and len(word) == 43
    suffix = word[len(first) :]
    assert all(b // 8 == 7 for b in suffix)
    slots = old["priority"][T]
    trace = tuple(DONORS.index(slots[x % 8 - 3]) for x in suffix if x % 8 >= 3)
    assert len(trace) == 18
    return trace


def match(old, panel, u, i, v, j):
    """Both endpoint entries identify the same directed payment, counted from one."""
    sender = tape(panel, u)[:i]
    receiver = tape(panel, v)[:j]
    out = old["doors"][str(u)].index(int(v))
    inc = 3 + old["priority"][str(v)].index(int(u))
    assert len(sender) == i and len(receiver) == j
    assert sender[-1] == 56 + out and receiver[-1] == 56 + inc
    assert sum(x % 8 == out for x in sender) == sum(x % 8 == inc for x in receiver)


def compare(old, row, priority):
    ready = old["ready"]
    assert old["donors"] == DONORS and str(old["target"]) == T
    assert [DONORS[i] for i in priority] == old["priority"][T]
    assert contacts(ready, old).total() == 27
    assert contacts(row["plain"], old).total() == 244
    assert receipt_trace(row["plain"], old)[:3] == priority
    assert row["plain"]["funding"] == ready["funding"]
    keys = {"".join(p) for p in permutations("012")}
    assert set(row["cases"]) == keys
    prepared = {**ready, "funding": dict(ready["funding"])}
    for u in DONORS:
        prepared["funding"][f"{u}/{len(tape(ready, u))}"] = [1]
    reference = row["cases"]["012"]
    for name, case in row["cases"].items():
        assert case["before"] == prepared
        assert case["free"] == reference["free"]
        assert receipt_trace(case["free"], old)[:3] == priority
        serial = case["serial"]
        assert receipt_trace(serial, old)[:3] == tuple(map(int, name))
        assert serial["funding"] == case["free"]["funding"] == prepared["funding"]
        assert serial["pages"] == case["free"]["pages"]
        assert contacts(serial, old) == contacts(case["free"], old)
        assert contacts(serial, old).total() == 256
        for u, w in old["trials"][name][0]["words"].items():
            assert serial["words"][u].startswith(w)
        # In serial trials only three entries of the catcher can depend on the command.
        words = {
            **serial["words"],
            T: (
                tape(serial, T)[:7]
                + tape(reference["serial"], T)[7:10]
                + tape(serial, T)[10:]
            ).hex(),
        }
        assert {**serial, "words": words} == reference["serial"]

    source = []
    assert len(row["variants"]) == 2
    for i, variant in enumerate(row["variants"]):
        before, free, restored = (variant[k] for k in ("before", "free", "restored"))
        funding = dict(ready["funding"])
        assert funding.pop(f"{DONORS[i]}/5") == [1]
        assert before == {**ready, "funding": funding} and free["funding"] == funding
        assert contacts(free, old).total() == (238, 234)[i]
        corrected = {**funding, f"{DONORS[i]}/6": [1]}
        assert restored == {**row["plain"], "funding": corrected}
        for u, w in ready["words"].items():
            assert free["words"][u].startswith(w)
        trace = receipt_trace(free, old)
        assert trace[:6] == priority * 2
        assert set(range(3)) - set(trace[6:8]) == {i}
        # An independent earlier witness gets no instruction about the selected donor.
        assert tape(free, W)[6] // 8 == 7
        assert int(tape(free, W)[6] % 8 >= 3) == i
        match(
            old,
            free,
            W,
            7 + i,
            DONORS[0],
            9 + i + old["priority"][str(DONORS[0])].index(int(W)),
        )
        match(old, free, DONORS[0], 13, T, 15)
        assert sum(x % 8 >= 3 for x in tape(free, T)[:15]) == 9
        source.append((trace[6:8], tape(free, T)))
    a, b = source
    first_change = next(
        j for j, (x, y) in enumerate(zip(a[1], b[1], strict=True)) if x != y
    )
    assert a[1][first_change] % 8 >= 3 and b[1][first_change] % 8 >= 3
    credit = sum(x % 8 >= 3 for x in a[1][: first_change + 1])
    assert row["variants"][0]["free"]["pages"] == row["variants"][1]["free"]["pages"]
    return priority, a[0], b[0], credit


def check():
    source = archive(HERE.parent, OLD)
    current = archive(HERE, NEW)
    return tuple(
        compare(old, row, priority)
        for old, row, priority in zip(
            source, current, ((1, 0, 2), (2, 0, 1)), strict=True
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Free order, credits 11–12 by source and first differing credit", check())
