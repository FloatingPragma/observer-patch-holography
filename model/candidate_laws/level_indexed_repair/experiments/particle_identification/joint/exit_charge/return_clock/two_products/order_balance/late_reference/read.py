"""Score the two paid causal branches and enumerate the unresolved coincidence."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARENT = runpy.run_path(str(HERE.parent / "read.py"))
BASE, prices, decode = (PARENT[k] for k in ("BASE", "PRICES", "decode"))


def validate(row, roster, sites):
    traffic, dates, words = Counter(), Counter(), defaultdict(str)
    state = prices(row["cold"], roster, traffic, dates)
    expected = {u: (int(i < 6), state[u][1]) for i, u in enumerate(sites)}
    assert state == expected
    flows = []
    for event in row["events"]:
        for u in event.get("fund", []):
            n, k = state[u]
            state[u] = n + 1, k
        replies = event.get("words", {})
        paid, receipts = decode(replies, roster)
        if "code" in event:
            assert (event["code"], paid.total()) in ((8, 0), (0, 1))
            if paid:
                assert next(iter(paid))[0] == event["permit"]
        for name, tape in replies.items():
            u = int(name)
            words[u] += tape
            for byte in bytes.fromhex(tape):
                n, k = state[u]
                if byte < 3:
                    assert n >= 2 and k == byte
                    state[u] = n - 1, (k + 1) % 3
                else:
                    state[u] = n + 1, k
        traffic.update(paid)
        dates.update(receipts)
        assert prices(event["panel"], roster, traffic, dates) == state
        if paid:
            flows.append(
                Counter(
                    {(sites.index(u), sites.index(v)): n for (u, v), n in paid.items()}
                )
            )
    return flows, dict(words), state


def assignments(flows):
    """All destinations for the B and A companion excesses, in that order."""
    positions = {(None, None)}
    for contacts in flows:
        paid = contacts.copy()
        born = {}
        # The direct catcher's distinct ticket identifies each emitter's double.
        for label, emitter, candidate, guide in ((0, 4, 10, 5), (1, 3, 9, 2)):
            if (emitter, candidate) in paid:
                assert paid.pop((emitter, candidate)) == paid.pop((emitter, guide)) == 1
                born[label] = guide
        for ticket in ((10, 4), (4, 3)):  # The optional acknowledgement to A.
            if ticket in paid:
                assert paid.pop(ticket) == 1
        outgoing = defaultdict(list)
        for u, v in paid.elements():
            outgoing[u].append(v)
        following = set()
        for left, right in positions:
            pair = (left, right)
            for u, ends in outgoing.items():
                assert len(ends) == pair.count(u)
            if left == right and left in outgoing:
                assert left == 2 and len(outgoing[left]) == 2 and not born
                pairings = (outgoing[left], outgoing[left][::-1])
            else:
                pairings = (tuple(outgoing.get(u, [u])[0] for u in pair),)
            for destinations in pairings:
                assert all(pair[i] is None for i in born)
                following.add(tuple(born.get(i, v) for i, v in enumerate(destinations)))
        positions = following
    return positions


def main():
    data, old = (BASE["load"](d / "books.json.gz") for d in (HERE, HERE.parent))
    sites = data["ring"] + data["rim"]
    assert data["ring"] == old["ring"] and data["rim"] == old["rim"]
    a, b, c, j = (sites[i] for i in (3, 4, 10, 2))
    assert (a, b, c, j) == (33360896, 32674305, 32674310, 33363969)
    assert len(data["groups"]) == len(old["groups"]) == 2
    for group, prior in zip(data["groups"], old["groups"], strict=True):
        cases, roster = group["cases"], group["roster"]
        assert len(cases) == 6 and roster == prior["roster"]
        captures = {1: Fraction(2, 3), 2: 1, 3: 1, 4: Fraction(2, 3)}
        assert all(
            Fraction(BASE["TASKS"][i].count(1 if i < 3 else -1), 3) == x
            for i, x in captures.items()
        )
        for name, slot, other in (("A", 3, 2), ("B", 4, 2)):
            assert PARENT["audit"](prior["cases"][name], roster, sites, [(slot, slot)])[
                0
            ] == [{slot: captures[slot], other: captures[other]}]
        for mode in ("direct", "relay"):
            gathered = []
            for setting in (
                ("early", "late") if mode == "direct" else ("early", "late", "free")
            ):
                row = cases[f"{mode}/{setting}"]
                events = row["events"]
                flow, words, state = validate(row, roster, sites)
                assert [u for e in events for u in e.get("fund", [])] == (
                    [b, b, a, a] if mode == "direct" else [b, b, c, a]
                )
                assert events[:2] == cases[mode + "/early"]["events"][:2]
                assert (
                    events[1]["words"] == prior["cases"]["B"][0]["cuts"][0]["entries"]
                )
                first = BASE["terminal_savings"](
                    row["cold"], events[1]["panel"], sites[6:]
                )
                assert first == [(1, 1, 1) if i == 4 else (0, 0, 0) for i in range(6)]
                assert {
                    u for u, (n, k) in state.items() if n != int(u in sites[:6])
                } == {sites[6 + i] for i in captures}
                assert all(state[sites[6 + i]][0] == 1 for i in captures)
                options = assignments(flow)
                expected = {
                    "early": {(7, 8)},
                    "late": {(8, 7)},
                    "free": {(7, 8), (8, 7)},
                }
                assert options == expected[setting]
                # Junction observes who arrived before each outgoing event.
                junction = [
                    roster[str(j)][0][byte] if byte < 3 else roster[str(j)][1][byte - 3]
                    for byte in bytes.fromhex(words[j])
                ]
                if setting == "free":
                    assert set(junction[:2]) == {a, sites[1]} and junction[2:] == [
                        sites[8],
                        sites[1],
                    ]
                else:
                    payers = [a, sites[1]] if setting == "early" else [sites[1], a]
                    assert junction == [payers[0], sites[8], payers[1], sites[1]]
                if mode == "direct":
                    savings = BASE["terminal_savings"](
                        row["cold"], events[-1]["panel"], sites[6:]
                    )
                    assert savings == [
                        (1, 1, 1) if i in captures else (0, 0, 0) for i in range(6)
                    ]
                    if setting == "late":
                        originals = [
                            cut["entries"]
                            for stage in prior["cases"]["BA"]
                            for cut in stage["cuts"]
                        ]
                        assert [e["words"] for e in events if "words" in e] == originals
                else:
                    assert [
                        (i, j)
                        for wave in flow
                        for i, j in wave.elements()
                        if (i, j) in {(10, 4), (4, 3)}
                    ] == [(10, 4), (4, 3)]
                    assert (
                        len(bytes.fromhex(words[c])) == 2
                        and bytes.fromhex(words[c])[-1] == 2
                    )
                    assert state[c] == (1, 0)
                gathered.append((words, events[-1]["panel"]))
            w0, panel = gathered[0]
            for words, last in gathered[1:]:
                assert last == panel and set(w0) == set(words)
                assert {u for u in w0 if w0[u] != words[u]} == {j}
        off = cases["relay/off"]
        flow, words, state = validate(off, roster, sites)
        assert [e["code"] for e in off["events"] if "permit" in e] == [8, 8]
        assert flow == [Counter({(3, 9): 1})] and c not in words and b not in words
        assert state[c] == (1, 2)  # one directly supplied grant, no capture or reply
    high, low = Fraction(1), Fraction(2, 3)
    assert (high - low) / low == Fraction(1, 2)
    assert (high - low) * (high + low) / (2 * low) == Fraction(5, 12)
    print(
        "Same B capture: direct A admission or paid catcher→B→A switches B's reference from 1 to 2/3."
    )
    print(
        "With both branches advancing through the acknowledgement, two arrive at the junction before either exits; both pairings fit."
    )
    print(
        "Only the junction's complete word changes within each mounting; all twelve final paid panels match."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
