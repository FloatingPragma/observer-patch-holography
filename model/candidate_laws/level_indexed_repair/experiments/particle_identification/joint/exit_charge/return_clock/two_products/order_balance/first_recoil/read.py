"""Measure reciprocal prices, the source coincidence and the signed pair at birth."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parent / "read.py"))
PAIR, prices, decode = BASE["PAIR"], BASE["PRICES"], BASE["decode"]
load = BASE["BASE"]["load"]


def paid(step, roster):
    code, words = step
    if code == 8:
        assert not words
        return None
    assert code == 0
    flow, _ = decode(words, roster)
    [edge] = flow.elements()
    return edge


def compare(row, roster, sites, weights, i, prior, mode, standard):
    u, c, j = sites[i], sites[6 + i], sites[2 if i == 3 else 5]
    src_edges, src_dates = decode(row["past"], roster)
    before = prices(row["before"], roster, src_edges, src_dates)
    flow, dates = Counter(), Counter()
    for tape in row["incoming"]:
        e, t = decode(tape, roster)
        flow.update(e)
        dates.update(t)
    after = prices(row["after"], roster, src_edges + flow, src_dates + dates)
    source = c, j
    assert {u, c, j} == before.keys() == after.keys()
    assert {k: n for k, (n, h) in before.items()} == {u: 1, c: 0, j: 1}
    assert src_dates[u] == src_dates[c] == 0
    assert src_dates[j] == int(i == 3 and prior == 4)
    if mode == "alternate":
        assert flow == Counter(
            {(roster[str(c)][0][0], c): 1, (sites[8 if i == 3 else 11], j): 1}
        )
    elif mode.endswith("off"):
        assert not flow
    else:
        assert flow == Counter({(u, c): 1, (u, j): 1})
    if mode == "science":
        assert row["incoming"] == [standard["cuts"][0]["entries"]]
        original_before = prices(standard["cold"], roster, src_edges, src_dates)
        original_after = prices(
            standard["cuts"][0]["panel"], roster, src_edges + flow, src_dates + dates
        )
        assert all(
            original_before[v] == before[v] and original_after[v] == after[v]
            for v in before
        )
    for v in source:
        assert after[v] == (before[v][0] + int(bool(flow)), before[v][1])
    q = dict(zip(sites, weights, strict=True))
    if mode in ("science", "preturned"):
        # Price offsets at the source are calibrated by q(source)-q(payee) per turn.
        n, h = before[u]
        payees = roster[str(u)][0]
        assert after[u] == (n, (h + 2) % 3)
        offset = sum(q[u] - q[payees[(h + k) % 3]] for k in range(2))
        assert offset == 0 and 2 * q[u] == q[c] + q[j] == -F(2, 3)
        assert (q[c], q[j]) == ((-1, F(1, 3)) if i == 3 else (-F(1, 3), -F(1, 3)))
    else:
        assert before[u] == after[u]
    costs = []
    for v, attempts in zip(source, row["costs"], strict=True):
        result = [paid(step, roster) for step in attempts]
        assert result[-1] == (v, u) and (v, u) not in result[:-1]
        assert all(p[0] == v for p in result if p)
        costs.append(result.count(None))
    ready = i == 3 and (prior is not None or mode.startswith("preturned"))
    assert costs == [4 - int(bool(flow)), 3 - int(ready) - int(bool(flow))]
    for n in (1, 2):
        for who in ("catcher", "relay"):
            shot = row["probes"][f"{n}/{who}"]
            returns = [
                p for s in shot["returns"] if (p := paid(s, roster)) and p[1] == u
            ]
            order = source if who == "catcher" else source[::-1]
            budget = {c: 3, j: n}
            assert returns == [
                (v, u) for v in order if budget[v] >= costs[source.index(v)]
            ]
            clicks = [paid(step, roster) for step in shot["source"]]
            k = after[u][1]
            for idx, click in enumerate(clicks):
                if idx < len(returns):
                    assert click == (u, roster[str(u)][0][(k + idx) % 3])
                else:
                    assert click is None
    return row["costs"], row["probes"]


def main():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    sites = data["ring"] + data["rim"]
    assert sites == old["ring"] + old["rim"]
    weights = PAIR["RET"]["effective_meter"](sites)
    assert len(data["groups"]) == len(old["groups"]) == 2
    for group, previous in zip(data["groups"], old["groups"], strict=True):
        roster = previous["roster"] | group["roster"]
        assert all(roster[k] == v for k, v in previous["roster"].items())
        results = {}
        for key, row in group["cases"].items():
            i, prior, mode = key.split("/")
            i = int(i)
            prior = None if prior == "None" else int(prior)
            kind = "A" if i == 3 else "B"
            program = kind if prior is None else ("BA" if i == 3 else "AB")
            stages = previous["cases"][program]
            expected = defaultdict(str)
            if prior is not None:
                for cut in stages[0]["cuts"]:
                    for v, tape in cut["entries"].items():
                        expected[v] += tape
            assert row["past"] == expected
            results[i, prior, mode] = compare(
                row, roster, sites, weights, i, prior, mode, stages[-1]
            )
        assert len(results) == 14
        for i, p in ((3, 4), (4, 3)):
            for prior in (None, p):
                assert results[i, prior, "alternate"] == results[i, prior, "science"]
        assert results[3, None, "preturned"] == results[3, 4, "science"]
        assert results[3, None, "preturned-off"] == results[3, 4, "off"]
        assert results[4, None, "science"] == results[4, 3, "science"]
    print(
        "A reciprocal prices (catcher, relay): first (3,2), second (3,1); B (3,2) in either order."
    )
    print(
        "One relay grant and three catcher grants fund the emitter's second test only for A-second or its preset copy."
    )
    print(
        "Each arrival reduces its own return price by one. New ingress reproduces the scientific probes at both targets."
    )
    print(
        "First signed pairs (candidate, relay): A (-1,+1/3), B (-1/3,-1/3). Both exhaust their source increment of -2/3."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
