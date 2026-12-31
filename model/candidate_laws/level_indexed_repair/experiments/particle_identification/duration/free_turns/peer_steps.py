"""What a change of return time means with the entire local release history."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys

Z = run_path(str(Path(__file__).with_name("peer_clock.py")))
P, A, S, C = (Z[k] for k in ("P", "A", "S", "C"))
PINS = {
    "step": "e92a2ebfe51e3d993c325cd1885fee4067686960912a79dd0d4e01af9b311ccc",
    "sign": "fb41bd0a4f68e3d0c2183bb315973990ed0a55bd7889fab15cec4b5a225c0441",
    "hold": "e783d031f1ac17a449ae546212c38e09689af18d63ec25f5493886eca4e698f1",
}
FIRST = (16, 29, 1)
RETURN = (5, 12, 1)


def difference(x, y, n=1):
    return P["add"](x.copy(), y, -n)


def histories(chart, books, area, **orders):
    """Include the full ordered issue/receipt prefix at each end, from the cut."""
    past = {}
    for h, raw in books.items():
        u = int(h)
        if u not in area:
            continue
        tape = bytes.fromhex(raw)
        count = Counter()
        for i, op in enumerate(tape):
            if op >= 3:
                payer = chart[u][1][op-3]
                count[payer] += 1
                past[payer, u, count[payer]] = tape[:i]
    return [(a, b, (*term, past[a], past[b]), people)
            for a, b, term, people in Z["panel"](chart, books, area, **orders)]


def shorter(chart, area, cases):
    route = json.loads((S["PEER"].parent / "forecast.json").read_text())["source"]
    assert set(cases) == {f"{n}/4/{w}" for n in (7, 8) for w in Z["WHEN"]}
    result = {}
    for key, row in cases.items():
        n, _, when = key.split("/")
        b = S["check_launch"](chart, row, when, when == "early", 23, route)
        word = C["entries"](chart, b, 31)
        first = [14, 46, -46] if when == "early" else [46, -46, 14]
        assert word[:6] == first + [-50, 50, -14]
        assert C["entries"](chart, b, 14)[:4] == [29, -31, 31, -29]
        assert C["entries"](chart, b, 16)[11:14] == [29, -7, 33]
        if n == "7":
            assert C["entries"](chart, b, 35)[:4] == [18, 52, -52, -56]
        else:
            assert C["entries"](chart, b, 52)[:6] == [33, -79, 35, 79, -35, -33]
        result[key] = histories(chart, b, area, when=when)
    return result


def estimate(cal, first, extra, books):
    """Prove the arithmetic progression without any external timing unit."""
    paths = {k: Z["elapsed"](edges) for k, edges in first.items()}
    baselines = {order: paths[f"{i}/{j}/early"]
                 for order, i, j in (("together", 5, 5), ("left", 5, 6), ("right", 6, 5))}
    step = difference(paths["6/6/early"], baselines["together"])

    def predicts(model, edges, value, order):
        delta = difference(Z["elapsed"](edges), baselines[order])
        return model.implies(difference(delta, step, value-5))

    # The old calibration leaves the change from seven to eight free.
    old = A["Calibration"](*first.values())
    missing = difference(difference(paths["8/8/early"], paths["7/7/early"]), step)
    assert not old.implies(missing)
    for edges in extra.values():
        assert not Z["extend"](old, [edges]).implies(missing)
    for when in Z["WHEN"]:
        pair = [edges for k, edges in extra.items() if k.endswith(when)]
        assert Z["extend"](old, pair).implies(missing)
    for edges in extra.values():
        assert predicts(cal, edges, 4, "right")

    # Read the actual order at 16, not the intended order of the arms.
    words = {(29, 33, -7): "together", (33, -7, 29): "left", (29, -7, 33): "right"}
    for arm, trials in books.items():
        lost, unresolved, counts = set(), set(), Counter()
        for key, (edges, word) in trials.items():
            i, j, _ = key.split("/")
            if Z["elapsed"](edges) is None:
                lost.add(key)
                continue
            order = words[word]
            if predicts(cal, edges, min(int(i), int(j)), order):
                counts[order] += 1
            else:
                unresolved.add(key)
        if arm == "27":
            assert lost == Z["CUT"] and unresolved == {"9/8/late", "10/8/late"}
            assert counts == {"left": 19, "right": 27, "together": 10}
            # Retrospective. A different case on 27 supplies the lost comparison.
            extra_cal = Z["extend"](cal, [trials["8/8/late"][0]])
            for key in unresolved:
                assert predicts(extra_cal, trials[key][0], 8, "right")
        else:
            assert not lost and not unresolved
            assert counts == {"left": 20, "right": 30, "together": 10}
    return step


def paid_order(chart, row, enabled, held):
    """Check the recorded conditions for the two grants, not service indices."""
    b, start = row["books"], row["prefix"]
    assert row["grants"] == [[12, 328, 1], [46, 179, 1], [16, 172, 3]] + [[3, 201, 1]]*enabled
    assert start["3"] == "03" and "16" not in start
    assert all(b[h].startswith(raw) for h, raw in start.items())
    assert chart[3] == [[8, 10, 0], [0, 8, 10]]
    assert chart[0] == [[3, 5, 7], [3, 5, 7]]
    assert chart[5] == [[12, 14, 0], [0, 12, 14]]
    assert C["entries"](chart, b, 12)[:8] == [-27, 27, -5, 27, -25, 5, -27, 27 if held else 25]
    if held:
        assert C["entries"](chart, b, 65)[:4] == [42, -40, 40, -92]
    if not enabled:
        assert "permit" not in row
        assert b["3"].startswith("030105") and b["5"].startswith("04020500")
        return
    permit = row["permit"]
    assert all(permit[h].startswith(raw) for h, raw in start.items())
    assert all(b[h].startswith(raw) for h, raw in permit.items())
    assert permit["3"] == "0301" and permit["29"] == "04" and chart[29][1][1] == 16
    # P enabled the payment by 3. Follow the next issues 3 -> 0 -> 5 -> 12.
    assert permit["0"] == "04020500" and b["0"].startswith("040205000301")
    assert permit["5"] == "0402" and b["3"].startswith("030102")
    assert b["5"].startswith("040203000501" + ("040502" if held else "040205"))


def positive(chart, area, archives, short, cal, step):
    """The two signed paths go in opposite directions on separate releases."""
    assert 3 not in area
    graph, span = P["graph"], S["span"]
    reverse = span(graph(short["7/5/late"]), RETURN, FIRST)
    assert reverse and sum(reverse.values()) == 1
    # The late trigger makes the reverse interval positive. The paid
    # forward link must be established separately on the new records.
    answers = {}
    for name in ("sign", "hold"):
        held = name == "hold"
        rows = archives[name]
        assert set(rows) == {f"{pair}/{kind}" for pair in ("7/9", "9/7")
                             for kind in ("control", "permit")}
        for pair in ("7/9", "9/7"):
            control, paid = (rows[f"{pair}/{k}"] for k in ("control", "permit"))
            assert control["actions"] == paid["actions"] and control["paid"] == paid["paid"]
            assert control["prefix"] == paid["prefix"]
            paid_order(chart, control, False, held)
            paid_order(chart, paid, True, held)
            after = [((0, 3, 1), (16, h, 1)) for h in chart[16][0]]
            histories(chart, control["books"], area, after=after)
            after.append((FIRST, (3, 0, 1)))
            edges = histories(chart, paid["books"], area, after=after)
            forward = span(graph(edges), FIRST, RETURN)
            if not held:
                assert forward is None
                continue
            assert forward and sum(forward.values()) == 3
            answers[pair] = P["add"](forward, reverse)

    # In the 9/7 test all but six terms cancel literally. Check both the
    # direct equality and a derivation using the separate calibration.
    direct = difference(Z["elapsed"](short["9/9/early"]), Z["elapsed"](short["7/7/early"]))
    assert len(direct) == 6 and direct == answers["9/7"]
    assert cal.implies(difference(direct, step, 2))

    # The swapped settings failed the frozen smaller calibration. The
    # retrospective extension uses only earlier, separate releases.
    gap = difference(answers["7/9"], step, 2)
    restricted = Z["extend"](cal, [short["10/8/early"]])
    assert not restricted.implies(gap)
    extended = Z["extend"](restricted, [short[k + "/early"] for k in ("10/7", "6/9", "9/6")])
    assert extended.implies(gap)


def check():
    chart, area, _, _, records, _ = Z["inputs"]()
    # Do not time passages through the controlled contact, even in training.
    area = area - {3}
    archives = {name: P["new_cases"](chart, name, pin) for name, pin in PINS.items()}
    new = shorter(chart, area, archives["step"])
    trials = {}
    for arm, rows in records.items():
        trials[arm] = {}
        for key, row in rows.items():
            b = row["books"]
            word = tuple(C["entries"](chart, b, 16)[11:14])
            edges = histories(chart, b, area, when=key.split("/")[-1])
            trials[arm][key] = edges, word
    first = {k: edges for k, (edges, _) in trials["67"].items()}
    short = {k: edges for k, (edges, _) in trials["27"].items()}
    cal = A["Calibration"](*first.values(), *new.values())
    step = estimate(cal, first, new, trials)
    assert sum(step.values()) == 2
    positive(chart, area, archives, short, cal, step)
    print("Four equal changes. Two ordered intervals sum to twice the change.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
