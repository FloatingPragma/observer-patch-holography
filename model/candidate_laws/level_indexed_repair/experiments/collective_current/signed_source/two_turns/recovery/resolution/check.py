"""Decode the common observer's marked window and only then examine the input records."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
read_books = runpy.run_path(str(HERE.parents[1] / "read.py"))["read_books"]
M, CLOSE = 33364068, 33363979
CATCH = (33363981, 33363989, 33360900)
LEADS = (
    (33363981, 33363982, 33363979, M),
    (
        33363989,
        33363990,
        33363985,
        33364080,
        33364087,
        33364084,
        33364091,
        33364094,
        33364093,
        M,
    ),
    (
        33360900,
        33360925,
        33360926,
        33360923,
        33360916,
        33360919,
        33360912,
        33363977,
        33364064,
        33364071,
        M,
    ),
)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(events, doors):
    # This decoder sees just the meter's own ordered book and physical contacts.
    code = []
    credit = 0
    for kind, peer, tag in events:
        credit += int(kind == "in")
        if tag:
            assert kind == "in" and peer == CLOSE and tag == 1
            return "".join(code), credit
        code.append(str(doors.index(peer) + (3 if kind == "in" else 0)))
    raise AssertionError("missing paid delimiter at the meter")


def reading(row, roster):
    events = []
    for block in [*row["challenges"], row["close"]]:
        local, _ = read_books(block, roster)
        events += local.get(M, [])
    code, credit = decode(events, roster[str(M)][0])
    close, _ = read_books(row["close"], roster)
    assert close[M][0] == ("in", CLOSE, 1) and ("out", M, 1) in close[CLOSE]
    return code, credit


def classify(data):
    table = defaultdict(lambda: defaultdict(list))
    for row in data["rows"]:
        if "standard" not in row:
            continue
        code, _ = reading(row, data["rosters"][row["priority"]])
        table[row["instrument"]][code].append(sorted(row["standard"]))
    return dict(table)


def calibration():
    table = classify(load(HERE / "calibration.json.gz"))
    assert len(table["ordered"]) == 8 and all(
        len(v) == 1 for v in table["ordered"].values()
    )
    assert all(
        any(len({len(s) for s in sets}) > 1 for sets in table[mode].values())
        for mode in ("otherOrder", "simultaneous")
    )
    return {k: v[0] for k, v in table["ordered"].items()}


def observed_input(menu, prefix, roster):
    balances = Counter()
    if menu["source"] is not None:
        balances[menu["source"]] += 1
    if menu["mode"] in ("pilot", "joint", "scienceFirst", "pilotFirst"):
        balances[33363969] += 1
    if menu["mode"] in ("task0", "task1"):
        balances[(33363992, 33363994)[int(menu["mode"][-1])]] += 1
    for block in prefix:
        _, sends = read_books(block, roster)
        for (u, v, tag), n in sends.items():
            assert tag == 0 and v // 2 % 257 != 139
            balances[u] -= n
            balances[v] += n
    assert all(n == 0 or (u in CATCH and n == 1) for u, n in balances.items())
    return sorted(u for u, n in balances.items() if n)


def expected(row, previous, roster):
    if "standard" in row:
        return sorted(row["standard"])
    trial = previous["exposures"][row["trial"]]
    actual = observed_input(
        trial, trial["science"], previous["rosters"][row["priority"]]
    )
    if row["extra"]:
        (u,) = row["extra"]
        _, sends = read_books(row["extraWords"], roster)
        (gap,) = set(CATCH) - set(actual)
        if u == gap:
            assert not sends
        else:
            assert sends == {(u, gap, 0): 1}
        actual = sorted([*actual, gap])
    return actual


def held():
    frozen = (HERE / "decoder.json").read_bytes()
    decoder = json.loads(frozen)
    data = load(HERE / "held.json.gz")
    previous = load(HERE.parents[1] / "side_contact/books.json.gz")
    calibration_data = load(HERE / "calibration.json.gz")
    levels = Counter()
    misses = []
    patterns = Counter()
    extras = Counter()
    held_standard = classify(data)
    assert held_standard == classify(calibration_data)
    examples = {}
    for row in data["rows"]:
        if "trial" not in row:
            continue
        roster = data["rosters"][row["priority"]]
        word, closing_credit = reading(row, roster)
        predicted = decoder.get(word)
        actual = expected(row, previous, roster)
        if row["extra"]:
            (u,) = row["extra"]
            extras["directAtMissingCatch" if u in CATCH else "thirdMatchedFlight"] += 1
        correct = predicted == actual
        if not correct:
            misses.append(
                dict(
                    menu=row["trial"],
                    extra=row["extra"],
                    word=word,
                    predicted=predicted,
                    actual=actual,
                )
            )
        levels[len(actual)] += 1
        patterns[tuple(actual)] += 1
        if word not in examples:
            examples[word] = dict(
                trial=row["trial"],
                extra=row["extra"],
                closingCredit=closing_credit,
                inferred=predicted,
                independent=actual,
            )
    assert levels == {0: 24, 1: 144, 2: 216, 3: 72}
    assert extras == {"thirdMatchedFlight": 36, "directAtMissingCatch": 36}
    assert Counter(
        (tuple(e["actual"]), e["word"], tuple(e["predicted"] or [])) for e in misses
    ) == {
        ((33363981, 33363989), "350", ()): 108,
        ((33360900, 33363981, 33363989), "34051", (33360900, 33363981)): 72,
    }
    assert sum("standard" in row for row in data["rows"]) == 24
    return dict(
        calibrationSHA256=sha256(frozen).hexdigest(),
        heldStandards=24,
        loads=dict(levels),
        patterns=[dict(catches=k, trials=v) for k, v in sorted(patterns.items())],
        thirdCaptures=dict(extras),
        errors=misses,
        examples=examples,
        aliasControls={
            mode: [
                dict(word=word, catches=sets)
                for word, sets in values.items()
                if len({len(s) for s in sets}) > 1
            ]
            for mode, values in held_standard.items()
            if mode != "ordered"
        },
    )


def echoes():
    archive = load(HERE / "echo.json.gz")
    old = load(HERE.parent / "books.json.gz")
    previous = load(HERE.parents[1] / "side_contact/books.json.gz")
    load_totals = Counter()
    controls = Counter()
    failures = []
    examples = {}
    for row in archive["rows"]:
        roster = archive["rosters"][row["priority"]]
        (collect,) = row["challenges"]
        projected = {
            u: bytes(w & ~16 for w in bytes.fromhex(s)).hex()
            for u, s in collect.items()
        }
        assert projected == row["silent"]
        if "trial" in row and not row["extra"]:
            assert projected == old["trials"][row["trial"]]["collect"]
        local, issues = read_books(collect, roster)
        closer, _ = read_books(row["close"], roster)
        window = local.get(M, []) + closer[M]
        # The readout depends only on received tags before a tagged payment
        # from the registered closing neighbour. No flight stages or senders
        # of the original grants are passed to the count.
        close_index = next(i for i, e in enumerate(window) if e[2] & 1)
        delimiter = window[close_index]
        assert delimiter[0:2] == ("in", CLOSE)
        prefix = window[:close_index]
        assert prefix == local.get(M, []) and ("out", M, delimiter[2]) in closer[CLOSE]
        free = [v for kind, v, tag in prefix if kind == "in" and not tag & 2]
        assert all(tag == 2 for kind, v, tag in prefix if kind == "out")
        forecast = len(free)
        actual = expected(row, previous, roster)
        probes = Counter(
            (s, t, 0)
            for lead in LEADS
            if lead[0] in actual
            for s, t in zip(lead, lead[1:])
        )
        unmarked = Counter({e: n for e, n in issues.items() if e[2] == 0})
        correct = forecast == len(actual)
        if not correct or unmarked != probes:
            failures.append(
                dict(
                    trial=row.get("trial"),
                    prior=row.get("extra", []),
                    standard=row.get("standard"),
                    expected=actual,
                    received=free,
                    missingCleanIssues=list((probes - unmarked).elements()),
                    extraCleanIssues=list((unmarked - probes).elements()),
                )
            )
        if "trial" in row:
            load_totals[len(actual), forecast] += 1
        else:
            controls[len(actual), forecast] += 1
        example_key = (("standard" if "standard" in row else "flight"), tuple(actual))
        if example_key not in examples:
            examples[example_key] = dict(
                trial=row.get("trial"),
                extra=row.get("extra", []),
                catches=actual,
                localBook=prefix,
                close=delimiter,
                count=forecast,
            )

    def table(counts):
        return [
            dict(captured=m, read=k, exposures=n)
            for (m, k), n in sorted(counts.items())
        ]

    assert not failures and load_totals == {
        (0, 0): 24,
        (1, 1): 144,
        (2, 2): 216,
        (3, 3): 72,
    }
    assert controls == {(0, 0): 2, (1, 1): 6, (2, 2): 6, (3, 3): 2}
    return dict(
        held=table(load_totals),
        standards=table(controls),
        failures=failures,
        examples=list(examples.values()),
    )


def delayed():
    data = load(HERE / "late.json.gz")
    results = []
    for row in data["rows"]:
        roster = data["rosters"][row["priority"]]
        in_order = [read_books(q, roster)[0].get(M, []) for q in row["challenges"]]
        close = read_books(row["close"], roster)[0][M][0]
        assert close[0:2] == ("in", CLOSE) and close[2] & 1
        paid = sum(
            event[0] == "in" and event[2] == 0 for phase in in_order for event in phase
        )
        results.append(
            dict(
                priority=row["priority"],
                deposits=row["standard"],
                unmarked=paid,
                meter=in_order,
                close=close,
            )
        )
        assert paid == min(2, len(row["standard"]))
    assert len(results) == 16
    assert {
        (r["priority"], tuple(r["deposits"]))
        for r in results
        if r["unmarked"] != len(r["deposits"])
    } == {(0, CATCH), (1, CATCH)}
    return results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=("calibration", "held", "echo", "late"))
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    result = {
        "calibration": calibration,
        "held": held,
        "echo": echoes,
        "late": delayed,
    }[args.group]()
    out = (
        HERE
        / {
            "calibration": "decoder.json",
            "held": "readings.json",
            "echo": "echoes.json",
            "late": "late.json",
        }[args.group]
    )
    text = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if args.record:
        out.write_text(text)
    assert out.read_text() == text
    if args.group == "late":
        print(len(result), "late standards")
    elif args.group == "echo":
        print(result["held"], len(result["failures"]))
    else:
        print(
            result
            if args.group == "calibration"
            else (result["loads"], len(result["errors"]), result["thirdCaptures"])
        )
