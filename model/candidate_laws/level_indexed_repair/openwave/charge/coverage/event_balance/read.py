"""Join the payments and read all three local task prices on each marked cut."""

from collections import deque
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SURVEY = runpy.run_path(str(HERE.parent / "explore.py"))


def read_run(words, sources, hands, near, priority):
    tapes = {int(u): deque(bytes.fromhex(t)) for u, t in words.items()}
    outlets = []
    for payer in sources:
        while True:
            issue = tapes[payer].popleft()
            door = issue & 7
            assert door == hands[payer]
            hands[payer] = (door + 1) % 3
            payee = near[payer][door]
            if payee == 40:
                outlets.append(payer)
                break
            receipt = tapes[payee].popleft()
            assert receipt & 7 == 3 + priority[payee].index(payer)
            assert receipt >> 3 == issue >> 3
            payer = payee
    assert not any(tapes.values())
    return outlets


def prices(panel, near, priority):
    """Return funded cost to each physical door, in its owner's mounting."""
    assert len(panel) == len(near)
    result = []
    for u, runs in enumerate(panel):
        assert len(runs) == 4 and runs[0] == [8, {}]
        costs = [None] * 3
        for cost, (status, words) in enumerate(runs[1:], 1):
            assert status == 0
            events = {int(i): bytes.fromhex(t) for i, t in words.items()}
            (issue,) = events.pop(u)
            door = issue & 7
            assert 0 <= door < 3 and costs[door] is None
            costs[door] = cost
            v = near[u][door]
            if v != 40:
                (receipt,) = events.pop(v)
                assert receipt & 7 == 3 + priority[v].index(u)
                assert receipt >> 3 == issue >> 3
            assert not events
        result.append(tuple(costs))
    return result


def audit():
    start, near, priority = SURVEY["survey"]()
    openings = SURVEY["MODEL"]["read"]("calibration.json.gz")["openings"]
    opening = next(
        row for row in openings if row["seed"] == 5007 and not row["reverse"]
    )
    data = json.loads(gzip.decompress((HERE / "receipts.json.gz").read_bytes()))
    groups = {}
    final_prices = {}
    for name, setup, releases, cuts in (
        ("shared/0", [1] * 14, [0], [1]),
        ("shared/1", [1] * 14, [1], [1]),
        ("six", [], [0] * 6, [3, 6]),
        ("outlet35/0", [0] * 6 + [1] * 3, [0], [1]),
        ("outlet35/1", [0] * 5 + [1] * 4, [1], [1]),
    ):
        row = data[name]
        hands = list(start)
        setup_words = row["preparation"]
        read_run(setup_words, setup, hands, near, priority)
        prices_at_cut = [prices(p, near, priority) for p in row["panels"]]
        inferred = [tuple(s.index(1) for s in panel) for panel in prices_at_cut]
        assert inferred[0] == tuple(hands)
        outlets = []
        donor = releases[0]
        prior = bytes.fromhex(opening["books"][donor] + setup_words.get(str(donor), ""))
        entry = len(prior)
        credit = sum((x & 7) >= 3 for x in prior)
        for k, (u, event) in enumerate(zip(releases, row["pulses"], strict=True), 1):
            words = event["words"]
            outlets += read_run(words, [u], hands, near, priority)
            tape = bytes.fromhex(words[str(u)])
            assert event["sourceEntries"] == [entry, entry + len(tape)]
            entry += len(tape)
            credit += sum((x & 7) >= 3 for x in tape)
            assert event["sourceCredit"] == credit
            if k in cuts:
                assert tuple(hands) == inferred[1 + cuts.index(k)]
        final_prices[name] = inferred[-1]
        groups[name] = {
            "outlets": outlets,
            "histograms": [tuple(p.count(i) for i in range(3)) for p in inferred],
            "changed": [
                sum(a != b for a, b in zip(s, t, strict=True))
                for s, t in zip(inferred, inferred[1:])
            ],
            "costs": [tuple(map(sum, zip(*p, strict=True))) for p in prices_at_cut],
        }
    six = groups["six"]
    assert six["outlets"] == [34, 32, 36, 35, 33, 37]
    assert six["costs"] == [(65, 88, 75), (90, 65, 73), (77, 82, 69)]
    assert six["changed"] == [31, 21]
    for source, multiset, changed in ((0, (12, 12, 14), 12), (1, (13, 12, 13), 10)):
        arm = groups[f"outlet35/{source}"]
        assert arm["outlets"] == [35] and arm["histograms"] == [multiset] * 2
        assert arm["changed"] == [changed]

    first, second = (data[f"shared/{u}"] for u in (0, 1))
    assert (
        first["preparation"] == second["preparation"]
        and first["panels"][0] == second["panels"][0]
    )
    for u in (0, 1):
        arm = groups[f"shared/{u}"]
        assert arm["outlets"] == [35] and arm["histograms"] == [
            (17, 6, 15),
            (9, 12, 17),
        ]
    differences = [
        i
        for i, (a, b) in enumerate(
            zip(final_prices["shared/0"], final_prices["shared/1"], strict=True)
        )
        if a != b
    ]
    assert differences == [0, 1, 5, 10, 15, 16, 27, 31, 36]
    assert (
        first["pulses"][0]["words"]["35"]
        == second["pulses"][0]["words"]["35"]
        == "fcf8fbf9"
    )
    groups["differentFinalStations"] = differences
    conserved = runpy.run_path(str(HERE / "check.py"))["check"]()
    weights = {u: Fraction(v) for u, v in conserved["outletValues"].items()}
    source0, source1 = map(Fraction, conserved["sourceValues"])
    even, odd = (
        3 * source0 - sum(weights[u] for u in ids)
        for ids in (six["outlets"][:3], six["outlets"][3:])
    )
    assert (even, odd) == (Fraction(-39, 2), 21)
    assert odd - even == 81 * (source0 - source1)
    return groups


def card(results):
    shared = results["shared/0"]
    return {
        "label": "Compare two grants at the same outlet",
        "evidence": "event_balance/README.md",
        "substrate": "Fund source 1 fourteen times. From that one cleared bank, release one grant at either 0 or 1. Buy each worker's three tasks on separate copies.",
        "observer": "Sources 0 and 1, outlet 35 and all 38 working observers",
        "clock": "Each source dates the release on its own notebook. Each worker counts its funded issues to each neighbour.",
        "reading": "Both grants reach 35. The starting and ending distributions of prices match between arms. A detector using these records assigns equal values even when its calibration is nonlinear. Named stations can still distinguish the arms.",
        "values": [
            {"label": "Common outlet", "value": str(shared["outlets"][0])},
            {
                "label": "Starting ready-door counts",
                "value": " / ".join(map(str, shared["histograms"][0])),
            },
            {
                "label": "Ending ready-door counts",
                "value": " / ".join(map(str, shared["histograms"][1])),
            },
            {
                "label": "Different final stations",
                "value": str(len(results["differentFinalStations"])),
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(audit(), indent=2))
