"""Reconstruct the questions, returns, local clocks and differential funding from tickets."""

from collections import Counter
from fractions import Fraction
import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
ticket = runpy.run_path(
    str(LAW / "experiments/particle_identification/matter/neutral_pair/read.py")
)
G, L, H, C = 4147, 4684, 4687, 4697
ORDER = [
    "flight",
    "question1",
    "answer1",
    "relay",
    "clock",
    "questions2",
    "wait",
    "answer2",
    "extraTask",
]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(trial, roster, delay):
    past, frames, balances = {}, {}, {}
    balance = Counter({int(u): n for u, n in trial["sourceGrants"].items()})
    for stage in ORDER:
        if stage not in trial["frames"]:
            continue
        words = trial["frames"][stage]
        edges, views = ticket["read"](words, roster, past)
        if stage == "question1":
            balance[L] += 1
        if stage == "clock":
            balance[C] += 9
        if stage == "questions2":
            balance[L] += 3
        if stage == "wait":
            balance[C] += 3 * delay
        for (s, t), n in edges.items():
            balance[s] -= n
            balance[t] += n
        frames[stage] = (edges, views)
        balances[stage] = balance.copy()
        past = ticket["append_books"](past, words)
    return frames, balances


def clock(frames, stage, home, peer, receive):
    selected = [
        e for e in frames[stage][1].get(home, []) if e[0] == receive and e[1] == peer
    ]
    assert len(selected) <= 1
    if selected:
        _, _, _, date, ident = selected[0]
        matching = [e for e in frames[stage][1][peer] if e[4] == ident]
        assert len(matching) == 1 and matching[0][0] != receive
        return date


def read():
    archive = load(HERE / "books.json.gz")
    matched = load(HERE / "matched.json.gz")
    short = load(HERE.parents[1] / "port_tracks/short_control/books.json.gz")
    result = {}
    for kind, data in [("primary", archive), ("matched", matched)]:
        for order, bank in data.items():
            analyzed = {}
            for key, trial in bank["trials"].items():
                name, gate, delay = key.split("/")
                held, delay = bool(int(gate)), int(delay)
                frames, balances = decode(trial, bank["roster"], delay)
                if name in ("A", "B"):
                    assert (
                        trial["frames"]["flight"]
                        == short[order]["trials"][f"{name}/0"]["flight"]
                    )
                replies = (
                    name in ("A", "B", "direct-G", "direct-both"),
                    name in ("direct-H", "direct-both")
                    or (name in ("A", "B", "direct-G") and not held),
                )
                if kind == "matched":
                    assert sum(trial["sourceGrants"].values()) == 2
                for stage, h, success in (
                    ("answer1", G, replies[0]),
                    ("answer2", H, replies[1]),
                ):
                    assert frames[stage][0] == (
                        Counter({(h, L): 1}) if success else Counter()
                    )
                assert frames["relay"][0] == (
                    Counter({(L, H): 1}) if replies[0] and not held else Counter()
                )
                assert frames["question1"][0] == Counter({(L, G): 1})
                assert frames["questions2"][0] == Counter(
                    {(L, h): 1 for h in (G, H, C)}
                )
                for stage, n in [("clock", 3), ("wait", delay)]:
                    assert frames[stage][0] == Counter(
                        {(C, u): n for u in bank["roster"][str(C)][0]}
                    )
                dates = [
                    clock(frames, "question1", L, G, False),
                    clock(frames, "answer1", L, G, True),
                    clock(frames, "questions2", L, H, False),
                    clock(frames, "answer2", L, H, True),
                ]
                assert dates == [
                    0,
                    1 if replies[0] else None,
                    3 + int(replies[0]),
                    4 + int(replies[0]) + delay if replies[1] else None,
                ]
                if all(replies):
                    ratio = Fraction(dates[3] - dates[1], dates[2] - dates[0])
                    assert ratio == 1 + Fraction(delay, 4)
                for h, qstage, astage, success in (
                    (G, "question1", "answer1", replies[0]),
                    (H, "questions2", "answer2", replies[1]),
                ):
                    if success:
                        assert clock(frames, qstage, h, L, True) == clock(
                            frames, astage, h, L, False
                        )
                if kind == "matched":
                    doors = bank["roster"][str(H)][0]
                    next_payee = doors[(doors.index(L) + 1) % 3]
                    extra = (
                        Counter({(H, next_payee): 1})
                        if name == "direct-both" and not held
                        else Counter()
                    )
                    assert frames["extraTask"][0] == extra
                    assert next_payee == 4680
                    if extra:
                        assert clock(frames, "extraTask", next_payee, H, True) == 1
                analyzed[key] = (
                    balances,
                    dates,
                    "".join(
                        trial["frames"].get(stage, {}).get(str(L), "")
                        for stage in ORDER
                    ),
                )
            for delay in (0, 1, 3):
                for route in ("A", "B"):
                    vals, dates, words = analyzed[f"{route}/0/{delay}"]
                    if kind == "primary":
                        blank = analyzed[f"dark/0/{delay}"][0]
                        locations = [G, G, L, H, H, H, H, L]
                        for stage, loc in zip(ORDER[:8], locations, strict=True):
                            difference = vals[stage].copy()
                            difference.subtract(blank[stage])
                            assert {k: v for k, v in difference.items() if v} == {
                                loc: 1
                            }
                        assert dates == analyzed[f"direct-both/1/{delay}"][1]
                    else:
                        assert (dates, words) == analyzed[f"direct-both/0/{delay}"][1:]
            result[f"{kind}/{order}"] = dict(
                exposures=len(analyzed),
                callerDates={str(n): analyzed[f"A/0/{n}"][1] for n in (0, 1, 3)},
                missingRelay=analyzed["A/1/0"][1],
                directTwoHeld=analyzed["direct-both/1/0"][1],
            )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    raw = json.dumps(read(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        with dest.open("x") as f:
            f.write(raw)
    assert dest.read_text() == raw
    print(
        "90 local echo trials, all bilateral tickets, clock and source controls verified."
    )
