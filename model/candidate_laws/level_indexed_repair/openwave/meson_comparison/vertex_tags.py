"""Count jointly verified episodes with bounded alternatives; check the ordinary payout controls."""

from collections import Counter, deque
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
WORK = HERE.parent / "charge_profile/terminal_work"
R = runpy.run_path(str(WORK / "read.py"))


def max_contaminated(accepted, alternatives):
    """Maximum distinct accepted episodes explainable by capped error causes.

    Each item of alternatives is an upper count and the episodes that its
    independent control allows this cause to spoil. One episode counts once.
    """
    accepted = set(accepted)
    slots = []
    for cap, eligible in alternatives:
        if type(cap) is not int or cap < 0:
            raise ValueError("A cap counts whole episodes")
        relevant = accepted.intersection(eligible)
        slots.extend([relevant] * min(cap, len(relevant)))
    owner = {}
    assigned = {}
    for start in accepted:
        # Find an augmenting path without limiting the number of matched events
        # to Python's maximum recursion depth.
        queue = deque([start])
        previous = {}
        free_slot = None
        while queue and free_slot is None:
            event = queue.popleft()
            for slot, eligible in enumerate(slots):
                if slot in previous or event not in eligible:
                    continue
                previous[slot] = event
                if slot not in owner:
                    free_slot = slot
                    break
                queue.append(owner[slot])
        while free_slot is not None:
            event = previous[free_slot]
            prior = assigned.get(event)
            owner[free_slot] = event
            assigned[event] = free_slot
            free_slot = prior
    return len(assigned)


def bounds(enrolled, tags, false_accepts, missed):
    """Bounds on true episodes within one frozen enrollment."""
    enrolled = set(enrolled)
    tags = [set(tag) for tag in tags]
    if not tags or any(not tag <= enrolled for tag in tags):
        raise ValueError("Supply measured predicates on the same enrollment")
    passed = enrolled.intersection(*tags)
    lower = len(passed) - max_contaminated(passed, false_accepts)
    upper = len(passed) + max_contaminated(enrolled - passed, missed)
    return lower, upper


def exhaustive():
    # Enumerate every assignment of each of three episodes to no error, or
    # one of two independent error causes. Test all allowed subsets and caps.
    universe = set(range(3))
    subsets = [{i for i in universe if mask & (1 << i)} for mask in range(8)]
    for first, second, cap1, cap2 in product(subsets, subsets, range(3), range(3)):
        counts = []
        for x, y in product(subsets, repeat=2):
            if (
                not x & y
                and x <= first
                and y <= second
                and len(x) <= cap1
                and len(y) <= cap2
            ):
                counts.append(len(x) + len(y))
        assert max_contaminated(universe, [(cap1, first), (cap2, second)]) == max(
            counts
        )


def measured():
    archive = R["load"](WORK / "books.json.gz")
    old = R["load"](R["READY"] / "books.json.gz")
    references = R["load"](R["PARTICLES"] / "joint/recurring_charge/books.json.gz")
    a, b, o = R["TERMINALS"]
    t = R["T"]
    rows = {}
    for priority, (panel, earlier) in enumerate(
        zip(archive["priorities"], old, strict=True)
    ):
        roster = panel["roster"]
        assert earlier["roster"] == roster and roster[str(t)][0] == [a, o, b]
        q, offsets = R["meter"](roster, references["support"], references["reporters"])
        for preparation, case in panel["cases"].items():
            source = earlier["cases"][preparation + "/3"]
            assert source["spent"] == case["spent"]
            holding, _, sign = R["energy_sign"](source["cuts"][0], roster, q, offsets)
            assert holding == 1
            for launch, arms in case["arms"].items():
                for switch in ("released", "shut"):
                    issue = arms[switch]["issue"]
                    local, contacts = R["read_books"](issue, roster)
                    own = [v for kind, v, bit in local.get(t, []) if kind == "out"]
                    assert all(payer == t and bit == 0 for payer, _, bit in contacts)
                    assert Counter(own) == Counter(v for _, v, _ in contacts.elements())
                    detections = {}
                    # Each payee has its own incoming word on the actual source
                    # release. The work assay is on a copy after that release.
                    for v in (a, b, o):
                        own_receiver = local.get(v, [])
                        assert all(
                            kind == "in" and payer == t and bit == 0
                            for kind, payer, bit in own_receiver
                        )
                        paid = R["count_work"]
                        key, full = f"{v}/0", panel["meterRoster"]
                        pilot = archive["pilots"][str(v)]
                        gain = paid(
                            arms[switch]["meters"][key], full, v, pilot, 0
                        ) - paid(arms["shut"]["meters"][key], full, v, pilot, 0)
                        assert gain == len(own_receiver) == own.count(v)
                        detections[v] = gain
                    rows[priority, preparation, launch, switch] = (
                        sign,
                        tuple(own),
                        detections,
                    )
    assert len(rows) == 192
    return rows, (a, b, o)


def check():
    exhaustive()
    rows, (a, b, o) = measured()
    enrolled = set(rows)
    # The source's calibrated old sign, positive payee records, and a
    # two-issue association are obtained from separately readable fields.
    joint = {
        key
        for key, (_, issued, _) in rows.items()
        if len(issued) == len(set(issued)) == 2
    }
    assert len(joint) == 24 and all(key[-1] == "released" for key in joint)
    parent = {
        s: {k for k, (sign, _, _) in rows.items() if sign == s} for s in (-1, 0, 1)
    }
    results = {}
    for name, s, pair in [("O B", -1, (o, b)), ("A O", 1, (a, o))]:
        first = {k for k, (_, _, g) in rows.items() if g[pair[0]] == 1}
        second = {k for k, (_, _, g) in rows.items() if g[pair[1]] == 1}
        tags = [parent[s], first, second, joint]
        assert bounds(enrolled, tags, [], []) == (8, 8)
        candidates = set.intersection(*tags)
        # Illustrative caps, deliberately applied after reading the native
        # proxy. These are not measured meson error rates or native errors.
        shared = set(sorted(candidates)[:2])
        possible = [(2, shared), (2, shared), (1, candidates)]
        assert bounds(enrolled, tags, possible, []) == (5, 8)
        erased = {min(candidates)}
        assert bounds(enrolled, [*tags, candidates - erased], [], [(1, erased)]) == (
            7,
            8,
        )
        results[name] = candidates
    assert not results["O B"] & results["A O"]
    # Keeping the eight good source tags and eight good receiver pairs
    # but matching the other source's pairs gives an empty intersection.
    wrong_pair = {k for k in joint if rows[k][2][a] == rows[k][2][o] == 1}
    old_neg = parent[-1] & joint
    assert len(old_neg) == len(wrong_pair) == 8
    assert bounds(joint, [old_neg, wrong_pair], [], []) == (0, 0)
    # Without excluding extra tracks, three payouts pass both two-payee tags.
    triples = {k for k, (_, issued, _) in rows.items() if len(issued) == 3}
    assert len(triples) == 24
    assert all(rows[k][2][v] == 1 for k in triples for v in (a, b, o))
    return len(enrolled), len(joint), len(triples)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the finite certificate.")
    n, j, t = check()
    print(
        f"{n} enrolled windows, {j} two-payee releases, 8 + 8 assigned proxy episodes."
    )
    print(
        f"Disjoint source/payee tags: 0 of 8. Both payee cuts alone also accept {t} triples."
    )
    print("Illustrative overlapping-error bounds 5..8; one erased tag 7..8.")
