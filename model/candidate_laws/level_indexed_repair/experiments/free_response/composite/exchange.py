"""Swap two paid preparations. Replay the two readers and all the task prices."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "clocks.py"))
study, design, stock = (reader[key] for key in ("study", "design", "stock"))
contacts = study["contacts"]
ARCHIVE = HERE / "exchange.json.gz"


def mounts():
    for key, names, edges in design["mounts"]():
        d = names[design["D"]]
        if d not in reader["lab"]["POSITIVE"]:
            continue
        x, k, u, b = [names[i] for i in (32674364, 32674341, 32674367, 32674360)]
        a, j, h = ((32674332, 32674309, 32674335) if d == 32674381 else
                   (32674326, 32674321, 32674323))
        assert stock[x] == stock[a] == 1
        assert stock.keys().isdisjoint((k, u, b, j, h))
        assert {a, j, h}.isdisjoint(set(edges).union(*(contacts(i) for i in edges)))
        assert contacts(a)[(contacts(a).index(j) + 1) % 3] == h
        opening = edges | {a: j, j: a, h: a}
        trials = (([u, a], [x, x]), ([h, x], [x, b]))
        yield key, names, opening, (u, h), trials


def collect(width):
    engine = runpy.run_path(str(HERE / "credits.py"))
    native, law = engine["native"], engine["whole"]
    data, rosters = {}, [{}, {}]
    for priority, roster in enumerate(rosters):
        mesh, raw_ids, _ = native["assemble"](width, priority, False)
        for key, names, edges, empty, trials in mounts():
            cold, ids = engine["opening"](mesh, raw_ids, names, edges, empty)
            # The price instrument takes its priority from compact index order.
            # Retain that ordering on the copies. Match every unmarked word.
            base, original = engine["opening"](mesh, raw_ids, names, edges, empty, readers=False)
            rows = data[f"{key}/{priority}"] = []
            for trial in trials:
                bank, copy = cold, base
                history = []
                for funding in trial:
                    history.append(native["record"](copy, original, edges, roster, funding))
                    copy = native["measure"](copy, original, funding, roster)[0]
                    grants = [ids[i] for i in funding]
                    bank = law.reserve(bank, grants)
                    law.advance_reserved(bank, grants)
                    assert bank.settled
                rows.append([history, engine["reports"](bank, ids, roster)])
    return dict(rosters=rosters, data=data)


def acquire(record):
    data = collect(4)
    assert data == collect(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with ARCHIVE.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw


def verify():
    data = study["book"](ARCHIVE)
    assert len(data["rosters"]) == 2
    checks = Counter()
    for priority, roster in enumerate(data["rosters"]):
        for i, (doors, payers) in roster.items():
            assert tuple(doors) == contacts(int(i))
            assert payers == sorted(filter(study["working"], doors), reverse=bool(priority))
        for key, names, edges, empty, trials in mounts():
            d, p, q, v = [names[design[s]] for s in ("D", "P", "Q", "V")]
            x, k, u, b = [names[i] for i in (32674364, 32674341, 32674367, 32674360)]
            h = empty[1]
            a = edges[h]
            j = edges[a]
            rows = data["data"].pop(f"{key}/{priority}")
            readings = []
            for (prep, source), (history, report) in zip(trials, rows, strict=True):
                assert [batch["grants"] for batch in history] == [prep, source]
                assert history[0]["cold"] == rows[0][0][0]["cold"]
                assert history[0]["cuts"][-1]["panel"] == history[1]["cold"]
                cuts, logs = study["charged_cuts"](history, edges, roster, empty)
                assert logs == reader["decode"](report, names, roster)
                assert reader["score"](report, names, roster) == (True, True)
                arm, other, end = (a, j, h) if source == [x, x] else (x, k, u)
                assert len(history[0]["cuts"]) == 3 and not cuts[2][0]
                assert cuts[2][2] == Counter([(arm, other), (other, arm), (arm, end)])
                assert cuts[2][1] == {arm: 2, other: 2}
                first_bid = history[1]["cold"][str(k)][0]
                assert (first_bid[0], first_bid[4]) == (1, x if arm == a else p)
                assert (logs[x][1] < 3) == (arm == a)
                caught, = [cut for cut in cuts if cut[0] == {d: 2}]
                assert [bid[0] for bid in caught[4][str(d)][:3]] == [0, 0, 1]
                delta = study["sparse"]({i: caught[1].get(i, 0) - cuts[2][1].get(i, 0)
                                         for i in cuts[2][1].keys() | caught[1].keys()})
                common = {p: 2, q: 2, v: 1}
                assert delta == (common if source == [x, x] else common | {k: 1, x: 1})
                assert sum(delta.values()) % 3 == sum(stock.get(i, 0) for i in source) % 3
                assert sum(caught[1].values()) % 3 == (0 if source == [x, x] else 2)
                readings.append(logs)
            first, second = readings
            changed = {i for i in first.keys() | second.keys() if first.get(i) != second.get(i)}
            assert study["readout"](first, k, roster)[:2] == [(x, 0), (names[32674342], 0)]
            assert first[k][1:4:2] == bytes(contacts(k).index(i) for i in (x, p))
            assert changed == {x, u, b, a, j, h}
            assert changed.isdisjoint(study["ball"](d, 2))
            assert changed & study["ball"](d, 3) == {x}
            checks[tuple(sorted(changed.intersection(names.values())))] += 1
    assert not data["data"]
    return dict(checks)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--repeat"], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    if sys.argv[1:]:
        acquire(sys.argv[1] == "--record")
    print(verify())
