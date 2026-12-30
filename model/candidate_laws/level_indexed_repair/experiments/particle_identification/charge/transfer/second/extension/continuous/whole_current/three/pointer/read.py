"""Predict five fresh door readings from outside payments on the live chart."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
past = run_path(str(HERE.parent / "read.py"))
reader = p["phase"]
PATH, GAIN = p["PATH"], p["GAIN"]
gain = dict(zip(PATH, GAIN, strict=True))
Q, chart, working = p["base"]["Q"], past["C"], past["W"]
outside = {v for u in PATH for v in chart(u) if v not in PATH}
assert len(outside) == 7 and all(working(v) for v in outside)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def calibration():
    folder = reader["HERE"]
    initial = load(folder / "books.json.gz")
    old = load(folder.parent / "books.json.gz")
    dials = []
    for key, data in initial.items():
        doors = {int(u): v for u, v in data["neighbours"].items()}
        priority = {int(u): v for u, v in data["priority"].items()}
        cycle = reader["read_trial"](
            data["calibration"]["cycle"],
            doors,
            priority,
            (0,) * 144,
            old[key]["direct"]["release"],
            False,
        )
        dial = {s: k for k, s in enumerate(cycle[:-1])}
        assert len(dial) == 144 and cycle[-1] == cycle[0]
        for u, g in gain.items():
            assert tuple(doors[u]) == tuple(chart(u))
            assert (3 * g - sum(gain.get(v, 0) for v in chart(u))) % 144 == 0
        for s, k in dial.items():
            for j, g in enumerate(GAIN):
                assert dial[reader["next_state"](doors, s, j)] == (k + g) % 144
        dials.append(dial)
    assert len(dials) == 2 and dials[0] == dials[1]
    return dials[0]


def local(survey, dial):
    def previous(u):
        h = next(k for k in bytes.fromhex(survey[str(u)]) if k < 3)
        return chart(u)[h - 1]

    return dial[tuple(previous(u) for u in PATH)]


def income(books):
    return Counter(
        chart(u)[k]
        for u in outside
        for k in bytes.fromhex(books.get(str(u), ""))
        if k < 3 and chart(u)[k] in gain
    )


def reading(c):
    return sum(n * gain.get(u, 0) for u, n in c.items()) % 144


def check(data, baseline, mode, dial, programs):
    assert data["launch"] == baseline["launch"]
    cut = past["start"](mode, data["launch"])
    reverse = mode == "opposite"
    rows = data["rows"]
    assert rows.keys() == programs.keys()
    reference = local(rows["blank"][1], dial)
    results = {}
    for name, funds in programs.items():
        old, survey, probe = rows[name]
        if name in baseline["rows"]:
            assert [old, probe] == baseline["rows"][name][::2]
        final, _, _ = past["replay"](cut, funds, old, reverse)
        past["replay"](final, dict.fromkeys(PATH, 2), survey, reverse, 2)
        past["replay"](final, {p["base"]["X"]: 1}, probe, reverse)
        assert set(PATH) <= cut[0] & final[0]
        external = income(old)
        raw = (local(survey, dial) - reference) % 144
        correction = reading(external)
        assert raw == (reading(funds) + correction) % 144
        results[name] = (raw, correction, tuple(external[u] for u in PATH))
    return reference, results


def internal(books):
    # Just the earlier entries of the five working observers. Each has one
    # resident at both settled endpoints. Every earlier payment has a sign.
    balances = {}
    for u, word in books.items():
        balances[u] = sum(1 if k < 3 else -1 for k in bytes.fromhex(word))
    assert set(balances) == set(PATH) and min(balances.values()) >= 0
    return balances


def main():
    dial = calibration()
    baseline = load(HERE.parent / "books.json.gz")
    data = load(HERE / "books.json.gz")
    parts = load(HERE / "parts.json.gz")
    trials = run_path(str(HERE / "parts.py"))["programs"]
    assert data.keys() == baseline.keys() == parts.keys() and len(data) == 4
    assert len(p["programs"]) == 53
    for mode, case in data.items():
        start, r = check(case, baseline[mode], mode, dial, p["programs"])
        other, a = check(parts[mode], baseline[mode], mode, dial, trials)
        assert start == other == 23
        for outcomes, cases, menu in (
            (r, case, p["programs"]),
            (a, parts[mode], trials),
        ):
            for k, (raw, correction, _) in outcomes.items():
                earlier = cases["rows"][k][0]
                hidden = internal({u: earlier.get(str(u), "") for u in PATH})
                assert all(hidden[u] == menu[k].get(u, 0) for u in PATH)
                assert reading(hidden) == (raw - correction) % 144
        assert [r[name][0] for name in ("blank", "positive", "negative")] == [0, 0, 0]
        donors = {
            next(iter(f)): r[k][0]
            for k, f in p["programs"].items()
            if sum(f.values()) == 1 and next(iter(f)) in Q
        }
        assert donors.keys() == Q.keys()
        for q, hist in [
            (1, {0: 12, 76: 3, 54: 2, 77: 1}),
            (-1, {0: 14, 54: 2, 76: 1, 3: 1}),
        ]:
            assert Counter(donors[u] for u in Q if Q[u] == q) == hist
        assert [r["inlet/" + str(i)][0] for i in range(5)] == [81, 91, 104, 109, 54]
        assert [r[k][0] for k in ("CC", "WW", "CW")] == [82, 94, 92]
        assert r["inlet/0"][2] == r["CC"][2] == (1, 1, 0, 1, 1)
        for name, n in [
            ("opposite", 41),
            ("equal", 26),
            ("odd", 75 if mode == "local" else 139),
            ("three", 98),
        ]:
            assert {r[name + "/" + side][:2] for side in ("left", "right")} == {(n, n)}

        def corrected(k):
            x, y, _ = a[k]
            return (x - y) % 144

        assert [corrected(k) for k in ("one-C", "one-second", "one-middle")] == [
            1,
            3,
            8,
        ]
        for suffix, half, raw in [("0", 4, [92, 105, 41]), ("72", 76, [130, 7, 93])]:
            keys = [k + "-" + suffix for k in ("first", "second", "pooled")]
            assert [a[k][0] for k in keys] == raw
            assert [corrected(k) for k in keys] == [half, half, 8]
        for i, (x, y) in enumerate(((2, 143), (50, 47), (98, 95))):
            keys = [f"{k}{i}" for k in ("u", "d", "ud", "uud", "udd")]
            assert [corrected(k) for k in keys] == [x, y, (x + y) % 144, 3, 0]
            assert [a[k][0] for k in keys[2:]] == [
                [74, 107, 104],
                [71, 54, 51],
                [64, 107, 104],
            ][i]
        print(
            mode,
            len(r) + len(a),
            "inlet grants recovered. Combined pairs",
            [corrected(f"ud{i}") for i in range(3)],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
