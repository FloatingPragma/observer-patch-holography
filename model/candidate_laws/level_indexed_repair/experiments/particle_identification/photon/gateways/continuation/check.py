"""Read X's next two ticket numbers and W's clock, independently of the service."""

import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "energy" / "guide_balance" / "reactions"))
from relay import past, tape_graph  # noqa: E402

X, Y, W = 32670726, 32670751, 32670746
A, B = 32670725, 32670721
INPUTS = (32670723, A, B)
ANSWER = {(1, 1): 0, (2, 1): 1, (1, 2): 7}


def join(*parts):
    return {k: "".join(row.get(k, "") for row in parts) for k in set().union(*parts)}


def address(name):
    return int(name[0]) * 2 + name[1]


def run():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    original = json.loads(
        gzip.decompress(
            (HERE.parent / "isolated_receiver" / "books.json.gz").read_bytes()
        )
    )
    chart, cases = data["roster"], data["cases"]
    extra = json.loads(gzip.decompress((HERE / "extra.json.gz").read_bytes()))
    assert len(cases) == 12 and data["grants"] == [A] * 3 + [B] * 2
    assert extra["grants"] == data["grants"] + [32670723]
    assert extra["cases"].keys() == cases.keys()
    zone = {X, *INPUTS} | {v for u in INPUTS for v in chart[str(u)][0]}
    assert len(zone) == 10
    assert {32670744, 32670748} <= zone and zone.isdisjoint(
        [Y, W, original["opening"], *original["shutter"]]
    )
    assert chart[str(X)][0] == list(INPUTS)
    opener, closer = original["opening"], original["shutter"][-2]
    assert original["shutter"][-1] == W
    for vacant, arm in product(range(2), repeat=2):
        common = {}
        first_numbers = set()
        for i, source in enumerate(INPUTS):
            case = cases[f"{vacant}/{arm}/{i}"]
            cut, tail, query, logs = (
                case[s] for s in ("cut", "flight", "query", "tickets")
            )
            initial, entire = join(cut, tail), join(cut, tail, query)
            assert all(k < 6 for w in entire.values() for k in bytes.fromhex(w))
            ref = original["cases"][f"{i}/{arm}/silent/prompt"]
            if not vacant:
                assert initial == ref["books"]
            _, issued, _, _ = tape_graph(cut, chart)
            assert set(issued) == {(source, v, 1) for v in chart[str(source)][0]} | {
                (opener, W, 1),
                (*original["shutter"][:2], 1),
            }
            assert len(cut[str(X)]) == 2
            holes = set(ref["spareVacancies"])
            assert holes == set(chart[str(source)][0]) - {X}
            assert not holes.intersection(ref["parked"])
            filled = set(ref["parked"]) | holes
            assert filled == common.setdefault("filled", filled)
            assert (tail, query) == common.setdefault("suffix", (tail, query))

            _, pre, before, _ = tape_graph(initial, chart)
            par, issues, receipts, clock = tape_graph(entire, chart)
            # Check the shutter before granting the assay. An induced late
            # arrival follows the close on W's own clock.
            start, end, science = (opener, W, 1), (closer, W, 1), (Y, W, 1)
            early, late = before[start][0], before[end][0]
            assert early in past(par, late) and clock[early] == 1
            arrival = receipts[science][0]
            if vacant:
                assert not any(u == X for u, _, _ in pre) and str(Y) not in initial
                assert science not in before and clock[late] == 2
                assert late in past(par, arrival) and clock[arrival] == 3
            else:
                assert before[science] == receipts[science]
                assert early in past(par, arrival) and arrival in past(par, late)
                assert clock[arrival] == 2 and clock[late] == 3

            pair = []
            assert query[str(X)].startswith("0305")
            assert all((u, X, 1) not in pre or u == source for u in (A, B))
            for offset, u in enumerate((A, B)):
                row = logs[str(X)][offset]
                sender, side, n = row["contact"]
                assert row["kind"] == "credit" and address(row["owner"]) == X
                assert address(sender) == address(row["peer"]) == u
                assert chart[str(u)][0][side] == X and row["packetLabels"] == 0
                key = (u, X, n)
                assert n == 1 + int(u == source)
                e = receipts[key][0]
                assert e == (X, len(initial[str(X)]) // 2 + 1 + offset)
                assert row["version"] == e[1] and row["clock"]["credit"] == clock[e]
                assert clock[e] == 2 + offset + int(not vacant and arm == 0)
                h = issues[key][0]
                sent = logs[str(u)][h[1] - len(initial.get(str(u), "")) // 2 - 1]
                assert sent["version"] == h[1] and sent["contact"] == row["contact"]
                assert sent["kind"] == "debit" and address(sent["peer"]) == X
                pair.append(n)
            first_numbers.add(pair[0])
            assert ANSWER[tuple(pair)] == (0, 1, 7)[i]

            more = extra["cases"][f"{vacant}/{arm}/{i}"]
            assert more["cut"] == cut and more["flight"] == tail
            assert more["query"] == common.setdefault("extra", more["query"])
            all_six = join(initial, more["query"])
            assert all(k < 6 for w in all_six.values() for k in bytes.fromhex(w))
            p6, paid6, heard6, clock6 = tape_graph(all_six, extra["roster"])
            if vacant:
                assert heard6[end][0] in past(p6, heard6[science][0])
                assert clock6[heard6[science][0]] == 3
            stamps = []
            for u in (32670744, 32670748):
                key = (u, Y, 1)
                assert (key in issues) == (not (vacant and arm == 1 and u == 32670744))
                send = paid6[key][0]
                assert send in past(p6, heard6[key][0])
                stamps.append(clock6[send])
                if key in issues:
                    assert clock[issues[key][0]] == clock6[send]
            assert tuple(stamps) == ((2, 1), (1, 2), (1, 1))[i]
        assert first_numbers == {1, 2}
    print(
        "All 12 X readings and 12 clock pairs agree. In the interrupted controls W receives from Y only during the probe."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
