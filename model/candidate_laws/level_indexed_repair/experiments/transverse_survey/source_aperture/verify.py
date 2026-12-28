"""Check every caller receipt, the concealed responses and the shell calibration."""

import json
from fractions import Fraction

from census import (
    ARMS,
    BEACONS,
    CALLER,
    HERE,
    classes,
    first_reply,
    load_books,
    members,
    menus,
    predicted,
)
from read import decode


def observations(record):
    """Read accumulated arrivals only from 7's incoming entries in this run."""
    seen, result = 0, []
    for credit, _, payload in record["caller"]:
        assert credit == 1910 + len(result)
        seen |= payload
        result.append(
            {h for slot, h in enumerate(record["slots"], 1) if seen & (1 << slot)}
        )
    return result


def check(record, mask_series, branch, doc):
    mounted = set(record["slots"]) - {record["mute"]}
    measured = observations(record)
    forecast = [set(members(m)) & mounted for m in mask_series]
    assert measured == forecast
    # Distinct reporter codes and a verified first receipt of the caller's bit.
    assert len(mounted) == (4 if record["mute"] is None else 3)
    assert set(map(int, record["firstChallenge"])) == set(record["slots"])
    _, local, _ = decode(doc, branch)
    locations = [e for e in local[CALLER] if e[1] == "receive"]
    for event, (credit, ticket, _) in zip(locations, record["caller"], strict=True):
        assert credit == event[0] and list(event[3]) == ticket
    assert record["trigger"] == record["caller"][0][:2]
    for name, (credit, ticket, word) in record["firstChallenge"].items():
        assert word & 1
        assert any(
            (r[0], r[1], list(r[3])) == (credit, "receive", ticket)
            for r in local[int(name)]
        )
    assert (
        record["releases"] == branch["releases"]
        and record["marks48"] == branch["marks48"]
    )
    return measured


def main():
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    doc = load_books()
    native = json.loads((HERE / "readings.json").read_bytes())
    original = json.loads(
        (HERE.parent.parent / "source_clock_gravity/concurrent.json").read_bytes()
    )
    assert native["opening"] != doc["opening"]
    profiles, signed = {}, {}
    for gate, arms in menus(doc).items():
        counts, times = [], []
        for arm in ARMS:
            branch, rec = arms[arm], native["menu"][gate][arm]
            m = predicted(doc, branch)
            assert m == predicted(doc, branch, reverse=True)
            profiles[gate, arm] = m
            seen = check(rec, m, branch, doc)
            counts.append(len(seen[1]))
            times.append(next(t for t, v in enumerate(seen) if v == set(BEACONS)))
            if gate == "even":
                incoming = [
                    r
                    for r in original["measurements"][arm]["book18"]
                    if r[1] == "receive"
                ]
                for r, (credit, ticket, carried, _) in zip(
                    incoming, rec["source18"], strict=True
                ):
                    assert [r[0], r[3], r[6]] == [credit, ticket, carried]
        signed[gate] = counts[0] + counts[3] - counts[1] - counts[2]
        assert times[0] + times[3] == times[1] + times[2]
        print(gate, "fixed-time counts", counts, "four-reply durations", times)
    assert signed == {"even": -1, "odd": 1, "first": 0}
    original_four = observations(native["menu"]["even"]["01"])
    muted = check(native["mute9"], profiles["even", "01"], doc["branches"]["01"], doc)
    assert all(m == o - {9} for m, o in zip(muted, original_four, strict=True))
    reordered = check(
        native["permute"], profiles["odd", "01"], doc["controls"]["odd"]["01"], doc
    )
    assert reordered == observations(native["menu"]["odd"]["01"])
    branch, m = doc["branches"]["00"], profiles["even", "00"]
    enrolled, combined = set(), [set() for _ in m]
    for rec in native["batches"]:
        seen = check(rec, m, branch, doc)
        assert not enrolled.intersection(rec["slots"])
        enrolled.update(rec["slots"])
        assert rec["source18"] == native["menu"]["even"]["00"]["source18"]
        for union, group in zip(combined, seen, strict=True):
            union.update(group)
    assert len(enrolled) == 36 and set(members(m[4])) <= enrolled
    assert [set(members(m[t])) for t in range(5)] == combined[:5]
    assert combined[2] == combined[3] < combined[4]
    assert [len(combined[t]) for t in (2, 3, 4)] == [14, 14, 35]
    sentinels = enrolled - combined[4]
    assert sentinels == {1} and first_reply(m, 1) == 7 and 1 in combined[7]
    aggregate = native["allSites"]
    grouped = classes(m, map(int, doc["stations"]))
    assert aggregate["enrolledCounts"] == [14, 21, 6390] == [len(g) for g in grouped]
    assert aggregate["source18"] == native["menu"]["even"]["00"]["source18"]
    assert (
        aggregate["marks48"] == branch["marks48"]
        and aggregate["releases"] == branch["releases"]
    )
    assert sum(len(g) for g in grouped) + 1 == len(doc["stations"])
    returned = 0
    all_sites = []
    for i, (credit, _, payload) in enumerate(aggregate["caller"]):
        assert credit == 1910 + i
        returned |= payload
        observed = [bool(returned & (1 << slot)) for slot in (1, 2, 3)]
        assert observed == [bool(set(members(m[i])) & g) for g in grouped]
        all_sites.append(observed)
    assert [
        next(t for t, reading in enumerate(all_sites) if reading[j]) for j in range(3)
    ] == [1, 4, 5]
    k = Fraction(4**3 - 3**3, 3**3 - 2**3)
    tolerance = Fraction(len(combined[4] - combined[3]), 2) / (1 + k)
    assert k == Fraction(37, 19) and tolerance == Fraction(399, 112)
    print(
        "Enrolled reply union at credits 1912, 1913, 1914:",
        [len(combined[t]) for t in (2, 3, 4)],
    )
    print(
        "Necessary per-reading allowance with r proportional to ticks since launch:",
        tolerance,
    )


if __name__ == "__main__":
    main()
