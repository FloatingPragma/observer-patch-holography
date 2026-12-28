"""Blindly decode the outgoing-side panels, then audit withheld source tickets."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from meter import PROBE, inventory, measure, radius, reports, signed, support  # noqa: E402
from verify import contacts  # noqa: E402


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def stopping(train, sites):
    observed = set()
    for n, tape in enumerate(train, 1):
        observed.update(reports([tape], sites, first=True))
        if observed == sites:
            return n
    raise ValueError("Scan never covered its enrolled stations")


def blind(panel, all_sites):
    output = {}
    for name, station in panel.items():
        doors = station["doors"]
        _, _, offsets = inventory(doors)
        needed = support(offsets)
        enrolled = set(range(len(doors))) if all_sites else needed
        reach = radius(doors, enrolled)
        trials = []
        for row in station["trials"]:
            assert set(row) == {"before", "after"}
            a, b = row["before"], row["after"]
            sizes = [len(a), len(b)]
            assert sizes == [stopping(t, enrolled) for t in (a, b)]
            assert max(sizes) <= 3**reach
            prior = reports(a, needed, first=False)
            later = reports(b, needed, first=True)
            result = measure(prior, later, offsets)
            short = measure(
                reports(a[-1:], needed, False), reports(b[:1], needed, True), offsets
            )
            assert result["sign"] is not None and short["sign"] is None
            trials.append(
                dict(
                    sign=result["sign"],
                    probes=sizes,
                    supportFirstCovered=[stopping(t, needed) for t in (a, b)],
                    shortMissing=short["missing"],
                )
            )
        output[name] = dict(
            reporters=sorted(needed),
            enrolled=len(enrolled),
            distance=reach,
            trials=trials,
        )
    return output


def validate(panel, sealed, predictions, all_sites):
    totals = Counter()
    assert (
        set(panel)
        == set(sealed)
        == {f"{s}/{p}" for s in (6200, 6251) for p in ("standard", "reversed")}
    )
    directories = [s["doors"] for s in panel.values()]
    assert len(directories[0]) == 38 and all(d == directories[0] for d in directories)
    assert directories[0] == load("../paths/books.json.gz")["1879/standard"]["doors"]
    for name, record in panel.items():
        hidden = sealed[name]
        hands = hidden["preparedHands"].copy()
        doors, priorities = record["doors"], record["priority"]
        _, q, offsets = inventory(doors)
        assert all(q[v] == 0 for row in doors for v in row if v == len(doors))

        def audit(tape, external, kind):
            rows = contacts(tape, doors, priorities, hands)
            to_collector = 0
            for u, row in enumerate(rows):
                assert sum(row[:3]) - sum(row[3:]) == external.get(u, 0)
                to_collector += sum(
                    row[k] for k, v in enumerate(doors[u]) if v == len(doors)
                )
            assert to_collector == sum(external.values())
            totals[kind + "CollectorTickets"] += to_collector
            totals[kind + "WorkingTickets"] += sum(sum(row[3:]) for row in rows)

        # Discharging three units per station from the stock-four opening
        # leaves the required one resident at every working register.
        audit(hidden["opening"], dict.fromkeys(range(len(doors)), 3), "settlement")
        assert len(record["trials"]) == (10 if all_sites else 9)
        labels = []
        for control, trial, outcome in zip(
            hidden["trials"], record["trials"], predictions[name]["trials"], strict=True
        ):
            for flight in trial["before"]:
                audit(flight, {PROBE: 1}, "probe")
            before = hands.copy()
            grants = {int(u): n for u, n in control["grants"].items()}
            labels.append(sorted(grants.items()))
            audit(control["source"], grants, "source")
            native_difference = signed(
                sum(row[b] - row[a] for row, a, b in zip(offsets, before, hands))
            )
            signed_grants = signed(sum(q[u] * n for u, n in grants.items()))
            assert native_difference == signed_grants == outcome["sign"]
            for flight in trial["after"]:
                audit(flight, {PROBE: 1}, "probe")
        assert len({tuple(k) for k in labels}) == len(labels)
        assert all(
            label in labels for label in ([], [(22, 1)], [(28, 1)], [(22, 1), (28, 1)])
        )
        if all_sites:
            assert [(28, 2)] in labels
    return dict(totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument(
        "--blind-only",
        action="store_true",
        help="Never open source keys or opening books",
    )
    args = parser.parse_args()
    out = {}
    for tag, all_sites in (("support-", False), ("", True)):
        panels = load(tag + "books.json.gz")
        forecasts = blind(panels, all_sites)
        if args.blind_only:
            print(
                json.dumps(
                    {k: [t["sign"] for t in f["trials"]] for k, f in forecasts.items()}
                )
            )
            continue
        counts = validate(panels, load(tag + "sealed.json.gz"), forecasts, all_sites)
        trials = [t for row in forecasts.values() for t in row["trials"]]
        print(
            tag or "all",
            len(trials),
            "correct;",
            dict(Counter(t["sign"] for t in trials)),
            "scan range",
            min(min(t["probes"]) for t in trials),
            max(max(t["probes"]) for t in trials),
            "missing from short scan",
            min(len(t["shortMissing"]) for t in trials),
            max(len(t["shortMissing"]) for t in trials),
            counts,
        )
        out["allSites" if all_sites else "supportOnly"] = dict(
            preparations=forecasts, tickets=counts
        )
    if not args.blind_only:
        serialized = json.dumps(out, sort_keys=True, indent=2) + "\n"
        path = HERE / "readings.json"
        if args.record:
            with path.open("x") as f:
                f.write(serialized)
        assert path.read_text() == serialized
