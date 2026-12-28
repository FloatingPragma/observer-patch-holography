"""All-launch exit survey and independent readback of native two-grant audits."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import after_source, book, door, trace  # noqa: E402
from survey import path  # noqa: E402

OPENINGS = ((202, 1502), (202, 1503), (2, 1502))
SOURCES = (0, 45)


def last_door(graph, hands, launcher, sink):
    for terminal in path(graph, hands, launcher, sink):
        pass
    return terminal


def forecast(state, sink):
    graph = [()] * sink
    hands = bytearray(sink)
    for h, row in state.items():
        graph[h] = row["near"]
        hands[h] = row["hand"]
    isolated = {h: last_door(graph, hands, h, sink) for h in sorted(state)}
    cohorts = {}
    for source in SOURCES:
        updated = hands.copy()
        for h, k in path(graph, hands, source, sink):
            updated[h] = (k + 1) % 3
        after = {h: last_door(graph, updated, h, sink) for h in sorted(state)}
        classes = {}
        for h, exit_before in isolated.items():
            same = exit_before == isolated[source]
            changed = exit_before != after[h]
            key = ("equal" if same else "different") + (
                "Changed" if changed else "Protected"
            )
            classes[h] = key
        counts = Counter(classes.values())
        assert counts["differentChanged"] == 0
        # Lowest ID per role. Changed and protected controls first look away
        # from the source. A failure is eligible even at the source itself.
        selected = {}
        for role, eligible in [
            ("forecastMiss", [h for h in state if classes[h] == "equalProtected"]),
            ("protected", [h for h in state if isolated[h] == after[h]]),
            ("changed", [h for h in state if isolated[h] != after[h]]),
        ]:
            if eligible:
                selected[role] = (
                    min(eligible)
                    if role == "forecastMiss"
                    else min(eligible, key=lambda h: (h == source, h))
                )
        cohorts[source] = dict(
            launches=len(state),
            isolatedSourceExit=isolated[source],
            counts={
                k: counts[k]
                for k in (
                    "equalChanged",
                    "equalProtected",
                    "differentChanged",
                    "differentProtected",
                )
            },
            selected=selected,
            forecastMisses=[h for h in sorted(state) if classes[h] == "equalProtected"],
            selectedForecasts={
                h: [isolated[h], after[h]] for h in sorted(set(selected.values()))
            },
        )
    return cohorts


def inspect(state, sink, source, launcher, raw):
    counts, legs, exits = {}, {}, {}
    for name, starts in (
        ("sourceFirst", [source, launcher]),
        ("probeFirst", [launcher, source]),
    ):
        prev = state
        counts[name], legs[name], exits[name] = Counter(), [], []
        for start, words in zip(starts, raw[name], strict=True):
            receipts, paid = trace(prev, words, start, sink)
            terminal = receipts[-1]
            assert terminal["to"] == sink and terminal["receipt"] is None
            counts[name].update(paid)
            exits[name].append(door(terminal))
            legs[name].append({"transfers": len(receipts), "terminal": terminal})
            prev = after_source(prev, book(words))
    assert counts["sourceFirst"] == counts["probeFirst"]
    assert sorted(exits["sourceFirst"]) == sorted(exits["probeFirst"])
    return legs, exits


def run():
    data = json.loads(gzip.decompress((HERE / "native.json.gz").read_bytes()))
    out = {}
    for level, seed in OPENINGS:
        key = f"{level}/{seed}"
        opening = data[key]
        state = {int(k): r for k, r in opening["sites"].items()}
        sink = opening["sink"]
        results = forecast(state, sink)
        for source, cohort in results.items():
            native = opening["audits"][str(source)]
            assert set(map(int, native)) == set(cohort["selected"].values())
            cohort["native"] = {}
            for launcher in map(int, native):
                legs, exits = inspect(
                    state, sink, source, launcher, native[str(launcher)]
                )
                s, p_after = exits["sourceFirst"]
                p, _ = exits["probeFirst"]
                assert cohort["isolatedSourceExit"] == s
                assert cohort["selectedForecasts"][launcher] == [p, p_after]
                cohort["native"][launcher] = legs
        out[key] = results
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions enabled")
    text = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    receipt = HERE / "results.json"
    if args.record:
        receipt.write_text(text)
    else:
        assert text == receipt.read_text()
