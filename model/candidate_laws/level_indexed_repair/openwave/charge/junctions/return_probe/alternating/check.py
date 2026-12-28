"""Decode each observation from its own grants and compare the common-history forecasts."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from words import DONORS, forecast, load, packed  # noqa: E402

ROSTERS = {"observer0": (0,), "observer1": (1,), "pooled": (0, 1)}
calibrate_panel = runpy.run_path(str(HERE.parents[1] / "check.py"))["calibration"]


def decode(local, cold):
    raw = bytes.fromhex(local["book"])
    base = len(bytes.fromhex(cold))
    positions = []
    for v, ns in local["grants"]:
        assert all(n == 1 for n in ns)
        positions.extend([v - base] * len(ns))
    assert len(positions) in (25, 26) and positions == sorted(positions)
    extra = len(positions) > 25
    if extra:
        assert positions[0] == 0 and raw and (raw[0] & 7) < 3
    stops = positions[-25:]
    assert 0 <= stops[0] and stops[-1] < len(raw)
    assert len(set(stops)) == 25
    words = [
        bytes(w & 7 for w in raw[x:y]).hex()
        for x, y in zip([0, *stops[:-1]], stops, strict=True)
    ]
    return extra, words


def directory(records, hubs, depth, use_own_mark, totals=False):
    groups = defaultdict(list)
    for donor, books in zip(DONORS, records, strict=True):
        key = []
        for h in hubs:
            own, words = books[h]
            segments = tuple(words[: depth + 1])
            if totals:
                events = bytes.fromhex("".join(segments))
                signature = (sum(x < 3 for x in events), sum(x >= 3 for x in events))
            else:
                signature = segments
            key.append((own if use_own_mark else None, signature))
        groups[tuple(key)].append(donor)
    return list(groups.values())


def score(groups, panel):
    r = Counter()
    for donors in groups:
        causes = {None if u is None else panel[u] for u in donors}
        if len(donors) == 1:
            r["origin"] += 1
            r["blank"] += donors == [None]
        if len(causes) == 1:
            r["panel"] += len(donors)
        r["blindBestOriginCorrect"] += 1
        r["blindBestPanelCorrect"] += max(
            Counter(None if u is None else panel[u] for u in donors).values()
        )
    return r


def cycle_turns(near, priority, books):
    outgoing, incoming = defaultdict(list), defaultdict(list)
    turns = []
    for u, tape in enumerate(books):
        words = bytes.fromhex(tape)
        sides = [w & 7 for w in words if (w & 7) < 3]
        counts = Counter(sides)
        assert counts[0] == counts[1] == counts[2] > 0
        assert all(b == (a + 1) % 3 for a, b in zip(sides, sides[1:]))
        assert 2 * len(sides) - len(words) == (6 if u in (0, 1) else 0)
        turns.append(counts[0])
        for w in words:
            side = w & 7
            if side < 3:
                v = near[u][side]
                if v < 38:
                    outgoing[u, v].append(w >> 3)
            else:
                incoming[priority[u][side - 3], u].append(w >> 3)
    assert outgoing == incoming and len(turns) == 38
    return tuple(turns)


def check():
    cal = load("calibration.json.gz")
    frozen = load("forecasts.json.gz")
    real = load("books.json.gz")
    assert [(r["seed"], r["reverse"]) for r in cal["openings"]] == [
        (s, v) for s in range(6000, 6016) for v in (False, True)
    ]
    assert (
        forecast(cal) == frozen
        and sha256(packed(frozen)).hexdigest() == real["forecastSHA256"]
    )
    panel, _ = calibrate_panel(cal["near"])
    acc = defaultdict(Counter)
    origin_depths = defaultdict(Counter)
    final_groups = []
    examples = {}
    observed_turns = set()
    challenge_totals = set()
    for row, menu, panel_books in zip(
        cal["openings"], frozen, real["panels"], strict=True
    ):
        records = []
        for donor, predicted, trial in zip(DONORS, menu, panel_books, strict=True):
            pair = trial["hubs"]
            observed_turns.add(
                cycle_turns(
                    cal["near"], cal["priority"][int(row["reverse"])], trial["cycle"]
                )
            )
            assert len(pair) == 2
            decoded = [decode(pair[h], row["books"][h]) for h in (0, 1)]
            assert [w for _, w in decoded] == predicted
            assert [own for own, _ in decoded] == [donor == 0, donor == 1]
            for _, words in decoded:
                pulses = words[1:]
                assert pulses == pulses[:6] * 4
                block = bytes.fromhex("".join(pulses))
                challenge_totals.add(
                    (sum(w < 3 for w in block), sum(w >= 3 for w in block))
                )
                assert all(
                    any(w != pulses[i % k] for i, w in enumerate(pulses))
                    for k in range(1, 6)
                )
            records.append(decoded)
        for who, hubs in ROSTERS.items():
            for mode, marked in (("directions", False), ("localGrants", True)):
                before = set()
                for q in range(25):
                    groups = directory(records, hubs, q, marked)
                    newly = {g[0] for g in groups if len(g) == 1}
                    assert before <= newly
                    origin_depths[who, mode][q] += len(newly - before)
                    before = newly
                    acc[who, mode, q].update(score(groups, panel))
                ties = [g for g in groups if len(g) > 1]
                if ties:
                    final_groups.append(
                        dict(
                            seed=row["seed"],
                            reverse=row["reverse"],
                            reader=who,
                            mode=mode,
                            groups=ties,
                        )
                    )
                acc[who, mode, "totals"].update(
                    score(directory(records, hubs, 24, marked, True), panel)
                )
        # A case needing pooled evidence even after all 24 individual challenges.
        for donor, pair in zip(DONORS, records, strict=True):
            if donor is None or "complementary" in examples:
                continue
            possible = []
            for h in (0, 1):
                possible.append(
                    [v for v, b in zip(DONORS, records, strict=True) if b[h] == pair[h]]
                )
            if (
                min(map(len, possible)) > 1
                and len(set(possible[0]) & set(possible[1])) == 1
            ):
                examples["complementary"] = dict(
                    seed=row["seed"],
                    reverse=row["reverse"],
                    donor=donor,
                    panel=panel[donor],
                    observer0=possible[0],
                    observer1=possible[1],
                )
        if "lastSplit" not in examples:
            for g in directory(records, (0, 1), 23, True):
                if (
                    len(g) > 1
                    and len(
                        {
                            tuple((b[h][0], tuple(b[h][1])) for h in (0, 1))
                            for u, b in zip(DONORS, records, strict=True)
                            if u in g
                        }
                    )
                    > 1
                ):
                    examples["lastSplit"] = dict(
                        seed=row["seed"],
                        reverse=row["reverse"],
                        candidates=g,
                        lastWords=[
                            dict(donor=u, words=[b[h][1][-1] for h in (0, 1)])
                            for u, b in zip(DONORS, records, strict=True)
                            if u in g
                        ],
                    )
                    break
    report = {}
    for who in ROSTERS:
        report[who] = {}
        for mode in ("directions", "localGrants"):
            rows = []
            for q in range(25):
                v = acc[who, mode, q]
                rows.append(
                    dict(
                        queries=q,
                        origin=v["origin"],
                        panel=v["panel"],
                        blank=v["blank"],
                        firstIdentified=origin_depths[who, mode][q],
                        bestOriginCorrect=v["blindBestOriginCorrect"],
                        bestPanelCorrect=v["blindBestPanelCorrect"],
                    )
                )
            report[who][mode] = dict(budgets=rows, totalsOnly=acc[who, mode, "totals"])
    assert len(observed_turns) == 1
    assert challenge_totals == {(84, 60)}
    return dict(
        issuedAndReceivedDuring24=next(iter(challenge_totals)),
        turnsAfterSix=next(iter(observed_turns)),
        scientificTrials=1216,
        blankTrials=32,
        forecastSHA256=real["forecastSHA256"],
        results=report,
        unresolvedAt24=final_groups,
        examples=examples,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Enable assertions")
    data = check()
    raw = json.dumps(data, indent=2, sort_keys=True) + "\n"
    p = HERE / "readings.json"
    if args.record:
        p.write_text(raw)
    assert p.read_text() == raw
    for who, x in data["results"].items():
        print(who, x["localGrants"]["budgets"][-1], x["localGrants"]["totalsOnly"])
