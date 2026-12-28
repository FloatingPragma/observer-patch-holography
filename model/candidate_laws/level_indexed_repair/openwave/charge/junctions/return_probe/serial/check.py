"""Read each continuous local page using its own grant marks. Audit steering separately."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from forecast import DONORS, first, load, measured_hands, menu, remote_length  # noqa: E402

sys.path.insert(0, str(HERE.parent / "held/full_cycle"))
from verify import phase  # noqa: E402


def local(cold, page, grants, hub, fixed):
    prefix = bytes.fromhex(cold)
    book = bytes(v & 7 for v in bytes.fromhex(page))
    dates = [
        v - len(prefix) for v, amounts in grants for amount in amounts if amount == 1
    ]
    scheduled = 162 if hub == 0 else 25
    assert len(dates) in (scheduled, scheduled + 1) and dates == sorted(set(dates))
    marks = dates[-scheduled:]
    remote = fixed if hub == 1 else 0
    end = marks[0] - remote
    assert end >= 0
    spans = [(0, end), *zip(marks[:24], marks[1:25], strict=True)]
    words = tuple(book[a:b].hex() for a, b in spans)
    assert all(words[1:])
    opening_credit = sum((v & 7) >= 3 for v in prefix)
    windows = [
        [
            opening_credit + sum(v >= 3 for v in book[:a]),
            opening_credit + sum(v >= 3 for v in book[:b]),
        ]
        for a, b in spans
    ]
    return words, windows


def mechanical(row, rec, cal, fixed):
    a, b = rec["auditLaunchEnds"], rec["auditBlockEnds"]
    raw = [bytes.fromhex(p) for p in rec["pages"]]
    near = cal["near"]
    prio = cal["priority"][int(row["reverse"])]
    hands = measured_hands(row["books"], near, prio)
    d = rec["donor"]
    phase(
        [p[:x].hex() for p, x in zip(raw, a, strict=True)],
        near,
        prio,
        hands,
        Counter([] if d is None else [d]),
        False,
    )
    post = hands.copy()
    phase(
        [p[x:y].hex() for p, x, y in zip(raw, a, b, strict=True)],
        near,
        prio,
        hands,
        Counter({0: 162}),
        True,
    )
    assert hands == post and b[1] - a[1] == fixed
    phase(
        [p[y:].hex() for p, y in zip(raw, b, strict=True)],
        near,
        prio,
        hands,
        Counter({1: 25}),
        False,
    )


def check():
    forecast = (HERE / "forecasts.json").read_bytes()
    spec = json.loads(forecast)
    native = load(HERE / "books.json.gz")
    assert native["forecastSHA256"] == sha256(forecast).hexdigest()
    fixed = remote_length()
    cals = {
        key: load(HERE.parent / folder / "calibration.json.gz")
        for key, folder in (("prior", "held"), ("fresh", "alternating"))
    }
    count = 0
    examples = {}
    coverage = []
    selected = dict(
        priorEqual=spec["prior"]["equalDepthLatest"][1],
        freshEqual=spec["fresh"]["equalDepthLatest"][1],
        priorSerial=spec["prior"]["latestAt1GivenAll24At0"][1],
        freshSerial=spec["fresh"]["latestAt1GivenAll24At0"][1],
    )
    alt = spec["alternatingControl"]
    selected["alternatingAlias"] = {k: alt[k] for k in ("seed", "reverse")}
    selected["alternatingAlias"]["origins"] = alt["groups"][0][:2]
    for opening in native["openings"]:
        seed, rev = opening["seed"], opening["reverse"]
        cal = cals["prior" if seed < 6000 else "fresh"]
        row = next(
            r for r in cal["openings"] if (r["seed"], r["reverse"]) == (seed, rev)
        )
        table = menu(cal, row)
        entries = {}
        for rec in opening["runs"]:
            wordtime = [
                local(row["books"][h], rec["pages"][h], rec["admissions"][h], h, fixed)
                for h in (0, 1)
            ]
            words = [x[0] for x in wordtime]
            # Blind classification over the full menu, including the blank.
            possible = [d for d, m in zip(DONORS, table, strict=True) if m == words]
            assert possible == [rec["donor"]] and possible[0] not in entries
            entries[possible[0]] = wordtime
            mechanical(row, rec, cal, fixed)
            count += 1
        if seed in spec["selectedFreshSeeds"]:
            assert set(entries) == set(DONORS)
        coverage.append(
            dict(
                seed=seed,
                reverse=rev,
                classified=len(entries),
                includesBlank=None in entries,
            )
        )
        for name, c in selected.items():
            if (c["seed"], c["reverse"]) != (seed, rev):
                continue
            x, y = [entries[d] for d in c["origins"]]
            readings = []
            for h in (0, 1):
                u, v = x[h][0], y[h][0]
                diff = first(u, v)
                readings.append(
                    dict(
                        hub=h,
                        firstDifference=diff,
                        words=None
                        if diff is None
                        else [
                            list(bytes.fromhex(u[diff])),
                            list(bytes.fromhex(v[diff])),
                        ],
                        creditWindows=None
                        if diff is None
                        else [x[h][1][diff], y[h][1][diff]],
                    )
                )
            examples[name] = dict(**c, readers=readings)
    assert set(examples) == set(selected)
    assert all(
        any(
            o["seed"] == s and o["reverse"] == rev and o["classified"] == 39
            for o in coverage
        )
        for s in spec["selectedFreshSeeds"]
        for rev in (False, True)
    )
    return dict(trajectories=count, coverage=coverage, examples=examples)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = check()
    raw = json.dumps(data, indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(f"Verified {data['trajectories']} uninterrupted native banks.")
