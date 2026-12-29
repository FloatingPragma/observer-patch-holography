"""Rebuild the level-specific neighbourhoods and run the actual service kernel."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import json
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
chart = run_path(str(HERE / "size_chart.py"))
work, geom = chart["work"], chart["geom"]
rig = run_path(str(work["METER"] / "capture.py"))
lab, x = rig["LAB"], rig["X"]
links, gates, address = chart["links"], chart["gates"], chart["address"]
Settlement = lab["SP"]["Settlement"]


def build(level, template, physical):
    # The transferred settings are the unfunded laboratory opening.
    # No later stock, hand, receipt, credit, mask or payment enters.
    old = template.a
    occupied = chart["stations"]()
    tested = {address(level, u) for u in occupied}
    tested.update(u for row in gates(level) for u in row)
    homes = {u // 2 for u in tested}
    homes.update(v // 2 for u in tested for v in links(level, u))
    sources = [h * 4**level // 4**202 for h in geom["source_homes"]]
    names = sorted(homes | set(sources) | {0, 3})
    ids = {2 * h + lane: 2 * i + lane for i, h in enumerate(names) for lane in (0, 1)}
    sink = len(ids)
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    active = np.zeros(sink + 1, dtype=bool)
    for u, i in ids.items():
        if not geom["drains"](level, u):
            active[i] = True
            for k, v in enumerate(links(level, u)):
                if not geom["drains"](level, v):
                    if u in tested:
                        assert v in ids and u in links(level, v)
                    near[i, k] = ids.get(v, sink)
    priority = np.sort(near, axis=1)
    priority[priority == sink] = -1
    stock = active.astype(np.int32)
    hand = np.zeros_like(stock)
    for u in occupied:
        i = ids[address(level, u)]
        j = physical[u]
        assert active[i] and old.active[j] and not old.mask[j]
        stock[i] = template.opening_stock[j]
        hand[i] = old.hand[j]
        assert stock[i] in (0, 1)
        # Compare working routes, including any silent receiving slots.
        for old_list, new_list, absent in (
            (old.near[j], near[i], old.sink), (old.priority[j], priority[i], -1)
        ):
            for a, b in zip(old_list, new_list, strict=True):
                if a == absent:
                    assert b == (sink if absent == old.sink else -1)
                else:
                    v = 2 * old.names[int(a) // 2] + int(a) % 2
                    assert b == ids[address(level, v)]
    for t, a, b, c, d, e in gates(level):
        for u in (t, b, c, d, e):
            stock[ids[u]] = 0
        for u, v in ((a, t), (t, a), (b, d), (c, e)):
            hand[ids[u]] = links(level, u).index(v)
    setup = replace(
        old, level=level, names=names, sources=[ids[2*h] for h in sources], bea=ids[7],
        near=near, priority=priority, sink=sink, active=active, stock=stock,
        hand=hand, mask=np.zeros(sink + 1, dtype=np.uint8),
    )
    cold = Settlement(setup).advance()
    assert cold.settled and not lab["book"](cold)
    return cold, ids


def compare(bank, ids, level):
    tests = gates(level)
    before = lab["book"](bank)
    assert all(u not in before for row in tests for u in row)
    for dose in (3, 1, 1):
        inputs = [ids[row[1]] for row in tests for _ in range(dose)]
        bank = lab["reserve"](bank, inputs)
        lab["admit"](bank, inputs)
        assert bank.settled
    final = lab["book"](bank)
    active = {u for row in tests for u in row}
    assert {u: w for u, w in final.items() if u not in active} == before
    def words(u):
        return list(bytes.fromhex(final.get(u, "")))
    reports = [(words(a), words(c)) for _, a, _, c, _, _ in tests]
    result = chart["result"](reports)
    assert result == level % 8
    for j, (t, a, b, c, d, e) in enumerate(tests):
        def written(u, path):
            return [links(level, u).index(v) for v in path]

        def heard(u, v):
            priority = sorted(w for w in links(level, u) if not geom["drains"](level, w))
            return 3 + priority.index(v)

        # The independent comparison reconstructs every entry at all six
        # stations, including the two unpaired issues into a real collector.
        assert words(b) == [heard(b, a)] * 2 + written(b, [d])
        assert words(d) == [heard(d, b)]
        strand = written(a, [t, b, c, t])
        if j == result:
            assert geom["drains"](level, t)
            assert not words(t) and not words(e)
            assert words(a) == strand + written(a, [b])
            assert words(c) == [heard(c, a)]
        else:
            assert words(t) == [heard(t, a)] * 2 + written(t, [a])
            assert words(a) == strand + [heard(a, t)] + written(a, [b, c])
            assert words(c) == [heard(c, a)] * 2 + written(c, [e])
            assert words(e) == [heard(e, c)]
    assert int(bank.stock[bank.a.sink]) == 2
    assert chart["reports"](level, {u: bytes(words(u)) for u in active if u in final}) == result
    return {str(u): final[u] for u in active if u in final}


def trial(level, sense, template, physical):
    path, ref = work["check"](sense)
    initial, ids = build(level, template, physical)
    expected = ref["rows"]
    for start in (0, len(path) - 7):
        branch = [address(level, v) for v in path[start:]]
        catch, books = rig["travel"](initial, ids, [branch[0]])
        assert books == {address(level, u): w for u, w in work["starts"]["bilateral"](path[start:]).items()}
        assert books == lab["book"](catch)
        restored = None
        for kind, has_x in (("optical", 1), ("direct", 1), ("A", 0)):
            body = catch if kind == "optical" else rig["control"](catch, ids, kind)
            for ap, xp in rig["menus"](1, has_x):
                ok = (ap, xp) == (1, 2 - has_x)
                end, stages = rig["assay"](body, ids, ap, xp, ok)
                assert [{str(u): w for u, w in stage.items()} for stage in stages] == expected[kind][f"{ap}/{xp}"]
                assert all(u < 2 * 4**12 for stage in stages for u in stage)
                assert (rig["TGT"] in stages[4]) == ok
                if ok:
                    if kind == "optical":
                        restored = end
                    assert rig["capacity"](end) == rig["capacity"](restored)
        if start == 0:
            report = compare(restored, ids, level)
    return report


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use --record to create a missing book archive. Enable assertions.")
    chart["structure"]()
    records = {}
    for sense in (-1, 1):
        template, physical, _ = rig["mounted"](3, sense, "flight", x)
        for level in chart["LEVELS"]:
            data = trial(level, sense, template, physical)
            original = records.setdefault(level, data)
            assert original == data
            print(f"Level {level}, sense {sense}. Both catches, 18 bids. Channel {level % 8}.", flush=True)
    file = HERE / "size_words.json"
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")) + "\n"
    if sys.argv[1:] and not file.exists():
        with file.open("x", encoding="utf-8", newline="\n") as out:
            out.write(raw)
    assert file.read_text(encoding="utf-8") == raw


if __name__ == "__main__":
    main()
