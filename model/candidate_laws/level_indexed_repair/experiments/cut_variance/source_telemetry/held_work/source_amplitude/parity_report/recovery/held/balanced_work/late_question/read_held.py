"""Check held questions against the independent source, relay and ticket readers."""

from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_recall import base, decode  # noqa: E402


def check():
    held = base.load(HERE.parents[1] / "books.json.gz")
    old = base.load(HERE.parent / "books.json.gz")
    raw = base.load(HERE / "held.json.gz")
    orig = base.load(HERE / "recall.json.gz")
    sites = {int(h): site for h, site in held["sites"].items()}
    assert set(raw["trials"]) == {"9", "11", "13", "15"}
    assert raw["tail"] == orig["tail"]
    free = base.book(raw["free"])
    tail = base.book(raw["tail"])
    ref = {}
    score = Counter()
    examples = orig["trials"]["1"]["0"]["arms"]
    # Index original deadlines by the actual output.
    deadlines = {int(w["51"] == "fdf8fb"): w for w in examples.values()}
    assert len(deadlines) == 2
    seen = {}
    for m, runs in raw["trials"].items():
        first = base.book(held["modes"]["location"]["runs"][m]["words"])
        second = base.book(old[m]["second"])
        src = base.after_source(sites, first)
        start = base.after_source(src, second)
        bits = [src[h]["debit"] - src[h]["credit"] - 3 for h in (0, 2, 4, 6)]
        assert bits[0] == bits[3] == 0
        x, y = bits[1:3]
        linked = old[m]["trials"]["true"]
        four, ready = base.local_relay(start, linked, bits, "true")
        assert tuple(bits) == four
        grants = raw["funding"][m]
        assert Counter(h for h, c, ns in grants for _ in range(sum(ns))) == Counter(
            h for h, c, ns in orig["funding"]["1"] for _ in range(sum(ns))
        )
        assert set(runs) == set(map(str, range(6)))
        for number, row in runs.items():
            ask = base.book(row["ask"])
            assert row["ask"] == orig["trials"]["1"][number]["ask"]
            previous, q = decode(start, grants, base.book(linked["relay"]), ask)
            assert previous == bits and q == int(number)
            asked = base.after_source(ready, ask)
            assert asked == ref.setdefault("posed", asked)
            target = [x, 1 - x, y, 1 - y, int(x != y), int(x == y)][q]
            scores = {"last": q % 2, "one": int(x + y > 0) ^ (q % 2), "circuit": target}
            assert row["arms"].keys() == scores.keys()
            for name, deadline in row["arms"].items():
                paid, dates, end = base.task(asked, deadline)
                assert dates["workTicket"] == (51, 0, 583)
                assert dates["collectedAt"] == (30, 3667, 1839)
                assert paid == scores[name] and deadline == deadlines[paid]
                assert end == ref.setdefault("paid", end)
                score[name] += int(paid == target)
                seen[m, q, name] = paid
    # Match the local payment to the marker on the unprogrammed continuation.
    final = base.after_source(ref["posed"], free)
    assert final == base.after_source(ref["paid"], tail)
    rows, _, _, sent, hit, _, _ = base.incidence(ref["posed"], free)
    local = [r for r in rows if r[0] == 51]
    ticket = next(r for r in local if r[3] < 3)
    marker = next(r for r in local if r[3] >= 3 and r[4][0] == 76)
    assert ticket[4] == (51, 0, 583) and rows[hit[ticket[4]]][0] == 30
    assert (marker[2], ticket[2], rows[hit[ticket[4]]][2]) == (1746, 1747, 1839)
    assert sent[marker[4]] >= 0 and len(sent) == 94843
    free_output = int(ticket[1] < marker[1])
    score["ordinary"] = sum(
        w == free_output for (m, q, name), w in seen.items() if name == "circuit"
    )
    assert score == {"last": 12, "one": 18, "circuit": 24, "ordinary": 12}
    assert len(sent) == 7 + sum(w % 8 < 3 for b in tail.values() for w in b)
    # At every fixed source and request type, each controller exchanges the
    # two final prompt labels or keeps both. No other pre-answer word changes.
    for (m, q, name), w in seen.items():
        assert seen[m, q ^ 1, name] == 1 - w
    print(
        "Free service",
        len(sent),
        "issues. First ticket and receipt, first marker",
        ticket,
        rows[hit[ticket[4]]],
        marker,
    )
    print("Held correct answers", dict(score))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
