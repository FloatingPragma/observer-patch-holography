"""Reconstruct source bids, causal echo tickets and two local clock readings on each arm."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
ARMS = ("C3", "blank", "direct")
DOSES = [(n, m) for n in (3, 6, 12) for m in (0, 2)]


def price(row, source, chart):
    return tuple(
        OLD["parent"]["price"](h, q, chart) for h, q in zip(source, row, strict=True)
    )


def accepted(left, right):
    return left is not None and right is not None and left["legs"] == right["legs"]


def examine(data, original):
    source, chart, trials = data["sources"], data["roster"], data["trials"]
    b, c = source
    assert source == original["sources"] and set(trials) == set(ARMS)
    for arm, trial in trials.items():
        old = original["rows"]["C3" if arm == "C3" else "blank"]["modes"]["route"][
            "formation"
        ]
        assert trial["formation"] == {
            h: old["cut"].get(h, "") + old["rest"].get(h, "")
            for h in old["cut"].keys() | old["rest"].keys()
        }
        assert price(trial["opening_bids"], source, chart) == (
            2,
            2 if arm == "blank" else 1,
        )
    homes = set(map(int, trials["C3"]["formation"]))
    endpoints = (
        homes | {v for h in homes for v in chart[str(h)]["doors"] if v is not None}
    ) - {b, c}
    pairs = sorted(
        (h, v) for h in endpoints for v in chart[str(h)]["doors"] if v in endpoints
    )
    assert pairs == list(map(tuple, data["pairs"])) and len(pairs) == 46
    assert all(len(trial["shots"]) == len(pairs) for trial in trials.values())
    counts = {arm: Counter() for arm in ("C3", "direct")}
    changes = {arm: Counter() for arm in counts}
    selected = []
    comparator = []
    untouched = 0
    for i, (h, v) in enumerate(pairs):
        programmes = {arm: trials[arm]["shots"][i] for arm in ARMS}
        assert all(len(group) == len(DOSES) for group in programmes.values())
        for k, (n, m) in enumerate(DOSES):
            shots = {arm: group[k] for arm, group in programmes.items()}
            obs = {
                arm: OLD["observe"](
                    s, h, v, chart, source, arm if arm != "direct" else "C3"
                )
                for arm, s in shots.items()
            }
            prices = {arm: price(s["bids"], source, chart) for arm, s in shots.items()}
            blank = shots["blank"]
            if not blank["words"].get(str(c)):
                # The directly filled C had no opportunity to alter any payment.
                assert all(
                    shots["direct"][field] == blank[field]
                    for field in (
                        "words",
                        "opening",
                        "last",
                        "armed",
                        "heard",
                        "returned",
                    )
                )
                untouched += 1
            for arm, ct in counts.items():
                left, right = obs[arm], obs["blank"]
                if left is None or right is None:
                    continue
                ct["both"] += 1
                if not accepted(left, right):
                    continue
                ct["route"] += 1
                shift = left["duration"] - right["duration"]
                if prices[arm] != (2, 1) or prices["blank"] != (2, 2):
                    if arm == "direct" and shift:
                        assert prices["direct"][1] == prices["blank"][1] == 1
                        ct["disturbed contrast"] += 1
                        changes["direct"][shift] += 1
                    continue
                ct["bids"] += 1
                if not shift:
                    continue
                ct["contrast"] += 1
                changes[arm][shift] += 1
                quiet = all(
                    not shots[a]["words"].get(str(x))
                    for a in (arm, "blank")
                    for x in source
                )
                ct["quiet"] += quiet
                if quiet:
                    ct["immediate"] += all(
                        shot["turn"] == shot["turn_issues"] == 0
                        for shot in (left, right)
                    )
                    if all(
                        shots[a]["opening"][str(x)] == [0, 0]
                        for a in (arm, "blank")
                        for x in (h, v)
                    ):
                        comparator.append((n + m, h, v, n, m, shots, obs))
                selected.append(
                    (
                        not quiet,
                        n + m,
                        sum(map(len, left["legs"])),
                        h,
                        v,
                        n,
                        m,
                        left["ticks"],
                        right["ticks"],
                    )
                )
    assert untouched == 175
    assert counts["C3"] == dict(
        both=236, route=231, bids=131, contrast=47, quiet=39, immediate=4
    )
    assert counts["direct"] == dict(
        both=241, route=241, bids=152, **{"disturbed contrast": 8}
    )
    assert changes == {"C3": {-1: 30, 1: 13, 2: 4}, "direct": {-1: 1, 1: 6, 2: 1}}
    quiet_rank, total, length, h, v, n, m, front, blank = min(selected)
    assert not quiet_rank and (total, length, n, m, front, blank) == (
        3,
        2,
        3,
        0,
        (1, 3),
        (0, 1),
    )
    assert str(h).endswith("788053") and str(v).endswith("788058")
    assert len(comparator) == 2
    _, h, v, n, m, shots, obs = min(comparator, key=lambda x: x[:5])
    assert (n, m) == (6, 0) and str(h).endswith("788046") and str(v).endswith("788043")
    assert [obs[arm]["ticks"] for arm in ARMS] == [(0, 2), (0, 1), (0, 1)]
    assert all(obs[arm]["legs"] == ([(h, v, 1)], [(v, h, 1)]) for arm in ARMS)
    events = {
        arm: OLD["ordered"](shot["words"], chart)[0] for arm, shot in shots.items()
    }
    assert events["C3"][v] == events["blank"][v] == events["direct"][v]
    side = next(j for j in chart[str(h)]["doors"] if str(j).endswith("788045"))
    for arm, journal in events.items():
        inputs = [u for u, dest, _ in journal[h] if dest == h]
        assert inputs == ([side, v] if arm == "C3" else [v, side])
    print(
        "C3/vacant: 236 paired echoes, 231 match paths, 131 keep both bids, 47 differing clocks including 39 with silent B,C."
    )
    print(
        "Direct/vacant: 152 matched retained pairs, zero timing contrasts; eight contrasts when the vacant site takes a deposit."
    )
    print(
        "Caller …788046: 2 vs 1 receipts, same reflector ticket order; neighbour …788045 arrives before or after the reply."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = OLD["load"](HERE / "books.json.gz")
    original = OLD["load"](HERE.parents[2] / "carrier/books.json.gz")
    assert set(data) == {"14", "18"} and data["14"] == data["18"]
    for width in ("14", "18"):
        print("Collar", width)
        examine(data[width], original)
