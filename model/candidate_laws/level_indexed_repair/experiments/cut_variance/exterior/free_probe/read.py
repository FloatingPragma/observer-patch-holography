"""Trace the actual released unit through both endpoints' archived books."""

from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from survey import CASES, archive, after_source, book, load, preparations  # noqa: E402


def trace(state, raw, source, sink):
    words = book(raw)
    used = Counter()
    credits = Counter()
    sent = Counter()

    def next_entry(h):
        i = used[h]
        used[h] += 1
        w = words[h][i]
        if w & 7 >= 3:
            credits[h] += 1
        r = state[h]
        return w, [r["credit"] + r["debit"] + i + 1, r["credit"] + credits[h]]

    out = []
    h = source
    while h != sink:
        issue, issued = next_entry(h)
        k = issue & 7
        assert k < 3
        v = state[h]["near"][k]
        sent[h, k] += 1
        ordinal = state[h]["sent"][k] + sent[h, k]
        received = None
        if v != sink:
            reply, received = next_entry(v)
            assert reply >> 3 == issue >> 3
            assert reply & 7 == 3 + state[v]["priority"].index(h)
        out.append(dict(ticket=[h, k, ordinal], to=v, issue=issued, receipt=received))
        h = v
    assert {h: len(row) for h, row in words.items()} == dict(used)
    return out, sent


def door(ticket):
    return tuple(ticket["ticket"][:2])


def read():
    observed = load(HERE / "flights.json.gz")
    forecast = json.loads((HERE / "forecasts.json").read_text())
    directions = json.loads((HERE / "directions.json").read_text())
    assert set(forecast) == set(observed) == {"1500", "1501"}
    output = {}
    for seed, cases in observed.items():
        data = archive(int(seed))
        sink = data["sink"]
        sources = {h for pair in data["sourcePairs"] for h in pair}
        output[seed] = {}
        for case, (_, left_mask, right_mask) in CASES.items():
            arms = cases[case]
            left, right = preparations(data, case)
            baseline = forecast[seed][case]
            launches = set(map(str, baseline["selected"].values()))
            examples = {}
            if case == "addition":
                examples = {
                    str(r["launcher"]): r
                    for r in directions[seed]["hopExamples"].values()
                }
                launches |= set(examples)
            assert launches == set(arms[str(left_mask)]) == set(arms[str(right_mask)])
            out = {}
            output[seed][case] = out
            if case == "addition":
                source_raw = data["modes"]["present"]["runs"]["1"]["words"]
                source, source_counts = trace(left, source_raw, 0, sink)
                assert list(door(source[-1])) == baseline["isolatedSourceExit"]
                assert launches == set(arms["probeFirst"])
            for h in sorted(launches, key=int):
                raw = arms[str(left_mask)][h]
                a, counts_a = trace(left, raw, int(h), sink)
                b, counts_b = trace(right, arms[str(right_mask)][h], int(h), sink)
                pred = baseline["forecasts"].get(h)
                if pred:
                    assert list(door(a[-1])) == pred["initialExit"]
                idx = next(
                    (i for i, (x, y) in enumerate(zip(a, b)) if door(x) != door(y)),
                    None,
                )
                evidence = out[h] = dict(
                    steps=[len(a), len(b)], terminal=[a[-1], b[-1]]
                )
                if idx is None:
                    assert (
                        len(a) == len(b)
                        and pred
                        and pred["fork"] is None
                        and h not in examples
                    )
                    for t, v in zip(a, b):
                        payer = t["ticket"][0]
                        assert (
                            t["issue"][1] - left[payer]["credit"]
                            == v["issue"][1] - right[payer]["credit"]
                        )
                        if t["to"] != sink:
                            recipient = t["to"]
                            assert (
                                t["receipt"][1] - left[recipient]["credit"]
                                == v["receipt"][1] - right[recipient]["credit"]
                            )
                else:
                    first, second = a[idx], b[idx]
                    u = first["ticket"][0]
                    assert u == second["ticket"][0]
                    before = all(x["ticket"][0] not in sources for x in a[: idx + 1])
                    if pred:
                        fork = pred["fork"]
                        assert fork["step"] == idx and fork["payer"] == u
                        assert fork["sides"] == [
                            first["ticket"][1],
                            second["ticket"][1],
                        ]
                        assert fork["payees"] == [first["to"], second["to"]]
                        assert fork["exits"] == [list(door(a[-1])), list(door(b[-1]))]
                        assert fork["beforeContact"] == before
                    if h in examples:
                        ex = examples[h]
                        assert idx == ex["steps"] > 0 and u == ex["payer"] and before
                        assert [first["to"], second["to"]] == [ex["old"], ex["new"]]
                        assert a[idx - 1]["to"] == b[idx - 1]["to"] == u
                    evidence["firstDifference"] = [first, second]
                    if case == "addition":
                        earlier = [e for e in source if e["ticket"][0] == u]
                        assert (
                            len(earlier) % 3
                            == (second["ticket"][1] - first["ticket"][1]) % 3
                        )
                        evidence["sourceIssuesAtPayer"] = len(earlier)
                        evidence["lastSourceIssueThere"] = earlier[-1]
                if case == "addition":
                    reversed_state = after_source(left, book(raw))
                    reverse, counts_rev = trace(
                        reversed_state, arms["probeFirst"][h], 0, sink
                    )
                    assert source_counts + counts_b == counts_a + counts_rev
                    assert sorted([door(source[-1]), door(b[-1])]) == sorted(
                        [door(a[-1]), door(reverse[-1])]
                    )
                    if door(a[-1]) != door(b[-1]):
                        assert door(source[-1]) == door(a[-1]) and door(b[-1]) == door(
                            reverse[-1]
                        )
                    evidence["sourceAfterProbeExit"] = reverse[-1]
            print(
                seed,
                case,
                len(launches),
                "paired flights; complete endpoint books verified",
            )
    return output


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    result = read()
    path = HERE / "readings.json"
    if args.record:
        path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    else:
        assert json.loads(path.read_text()) == result
