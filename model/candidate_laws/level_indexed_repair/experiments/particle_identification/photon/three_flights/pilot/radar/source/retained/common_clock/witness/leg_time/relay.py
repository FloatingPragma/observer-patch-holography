"""Read each handling interval twice with controls on the receiver priorities."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
m = run_path(str(HERE / "read.py"))
L = m["LOCAL"]
P = L["R"]["P"]
load = m["load"]


def measure(raw, path, bare, order):
    pilots = {}
    original = {}
    for u in path[:-1]:
        (v,) = set(P["peers"](u)) - set(path)
        pilots[u] = v
        if u == 1950 or order == "normal":
            continue
        before = list(P["inputs"](u, False))
        priority = before.copy()
        priority.remove(v)
        priority.insert(0 if order == "first" else 2, v)
        original[str(u)] = bytes(
            3 + before.index(priority[op - 3]) if op >= 3 else op
            for op in bytes.fromhex(raw[str(u)])
        ).hex()
    # Return each receiver slot to the original chart, then match ordinals.
    pages = raw | original
    motors = set(pilots.values())
    log, _ = L["signed"](pages, False)
    for v in motors:
        assert Counter(w for side, w, _ in log[v] if side == "out") == {
            u: 36 for u in P["peers"](v)
        }
    assert m["J"]["strip"](pages, {v: 36 for v in motors}) == bare
    marks = {}
    for u, v in pilots.items():
        events = []
        date = 0
        for side, w, ink in log[u]:
            assert not ink
            if w == v:
                assert side == "in"
                date += 1
            else:
                events.append((side, date))
        assert date == 36
        (s, a), (t, b) = events
        assert (s, t) == (("out", "in") if u == 1950 else ("in", "out"))
        marks[u] = a, b - a
    return marks


def predict(relays):
    # The local journal has exactly one non-pilot credit, one issue,
    # and the 36 credits from its pilot (in one receiver slot).
    waits = {}
    for u, raw in relays.items():
        words = list(bytes.fromhex(raw))
        counts = Counter(words)
        (pilot,) = [op for op, n in counts.items() if n == 36]
        (intake,) = [op for op in counts if 3 <= op <= 5 and op != pilot]
        (out,) = [op for op in counts if op < 3]
        assert len(words) == 38 and 3 <= pilot <= 5
        i, j = words.index(intake), words.index(out)
        assert i < j
        wait = words[i + 1 : j].count(pilot) - int(intake < pilot)
        assert wait >= 0
        if wait:
            waits[u] = wait
    assert len(relays) % 2 == 1
    return waits, (len(relays) + 1) // 2 + sum(waits.values())


def locate(expected, phase):
    records = load(HERE / "locate.json.gz")
    assert records.keys() == expected.keys()
    seen = set()
    for key, path in expected.items():
        for order in ("normal", "first", "last"):
            trials = records[key][order]
            outcomes = {}
            for trial in trials:
                raw = trial["pages"]
                # Give the reader only the local tapes from the roster.
                # Do not pass the path order, other trials, key or endpoint.
                relays = {str(u): raw[str(u)] for u in sorted(path[1:-1])}
                waits, duration = predict(relays)
                assert waits == trial["key"]
                seen.update(waits)
                marks = measure(raw, path, phase[key]["bare"], order)
                assert marks[1950] == (5, duration)
                outcomes[tuple(sorted(waits.values()))] = raw["1950"]
            assert set(outcomes) == {(), (4,), (1, 3), (1, 1, 2)} and len(trials) == 4
            zero = outcomes.pop(())
            assert zero not in outcomes.values() and len(set(outcomes.values())) == 1
    print(
        "192 held predictions, 48 indistinguishable triples at 1950,",
        len(seen),
        "different delayed relays",
    )


def main():
    phase = load(HERE.parent / "phase.json.gz")
    records = load(HERE / "service.json.gz")
    expected = {}
    for key, spec in phase.items():
        path = L["R"]["free_path"](spec["bare"], 1950)
        if path[-1] == 1950:
            expected[key] = path
    assert records.keys() == expected.keys() and len(records) == 16
    locate(expected, phase)
    totals = Counter()
    for key, path in expected.items():
        # Independent pilot observations from the original phase crossover.
        observed = set()
        for pages in phase[key]["cross"]["164"]["shots"].values():
            log, _ = L["signed"](pages, False)
            tape = log[1950]
            left = next(
                i for i, (s, u, _) in enumerate(tape) if (s, u) == ("out", 1947)
            )
            right = next(
                i for i, (s, u, _) in enumerate(tape) if (s, u) == ("in", 1949)
            )
            observed.add(sum(u == 1945 for _, u, _ in tape[left + 1 : right]))
        (t,) = observed
        assert len(path) - 1 == 2 * t
        for order in ("normal", "first", "last"):
            for launch in (2, 5):

                def read(delay):
                    return measure(
                        records[key][order][f"{launch}/{delay}"],
                        path,
                        phase[key]["bare"],
                        order,
                    )

                a, b = read(0), read(2)
                assert a[1950] == (launch, t) and b[1950] == (launch, t + 2)
                assert len(a) == len(path) - 1
                handling = 0
                for prev, u in zip(path, path[1:-1]):
                    slots = list(P["inputs"](u, False))
                    (v,) = set(slots) - set(path)
                    base = (
                        int(slots.index(prev) < slots.index(v))
                        if order == "normal"
                        else int(order == "last")
                    )
                    assert a[u][1] == base
                    assert b[u][1] == base + 2 * int(u == 417)
                    assert b[u][0] - a[u][0] == 2 * int(path.index(u) > path.index(417))
                    handling += base
                totals[order, t, handling] += 1
                for marks in (a, b):
                    # Predict the endpoint date from the forwarding books alone.
                    added = sum(marks[u][1] for u in path[1:-1]) - handling
                    assert marks[1950][1] == (len(path) - 1) // 2 + added
    print("192 releases. Launch pairs grouped by order, loop periods, prompt relay sum")
    for k, n in sorted(totals.items()):
        print(*k, n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
