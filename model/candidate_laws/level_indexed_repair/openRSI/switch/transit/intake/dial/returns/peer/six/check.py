"""Two paths to observer 131 and an ambiguity before it hears from 186."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from runpy import run_path

RET = run_path(str(Path(__file__).resolve().parents[2] / "check.py"))
TEST, READ, CLOSE = RET["TEST"], RET["READ"], RET["CLOSE"]

# Each pair of paths has the same endpoints. Subtract the first arrow
# of the last path, which points from 71[82] to 96[62].
PATHS = [
    [(96, 51), (131, 28), (96, 53)],
    [(96, 51), (71, 70), (96, 53)],
    [(96, 60), (131, 33), (170, 25), (131, 35), (96, 62)],
    [(96, 60), (71, 80), (100, 61), (71, 82), (96, 62)],
    [(96, 62), (131, 36), (170, 27), (215, 13), (170, 28), (131, 38), (96, 67)],
    [
        (96, 62),
        (71, 82),
        (100, 63),
        (71, 84),
        (96, 64),
        (71, 86),
        (100, 66),
        (71, 88),
        (96, 67),
    ],
]


def paths(rc, edges, direct, first):
    early = [(131, 54), (170, 43), (131, first)]
    later = [(131, 57), (170, 46), (131, 58)]
    if not direct:
        later[1:1] = [(170, 45), (215, 25)]
    weights = [0] * 6 + [-1, 1] if direct else [-1, 1, 2, -2, -1, 1, -2, 1]
    stages, fees, stops = Counter(), Counter(), Counter()
    for i, (path, w) in enumerate(zip(PATHS + [early, later], weights, strict=True)):
        for j, (a, b) in enumerate(pairwise(path)):
            sign = w
            if (i, j) == (5, 0):
                a, b, sign = b, a, -w
            assert (rc[a], rc[b]) in edges
            stages[a, b] += sign
            fees[a[0], b[0]] += sign
            stops[b] += sign
            stops[a] -= sign
    factor = 1 if direct else 2
    assert not any(fees.values())
    assert stops == Counter(
        {(131, 58): 1, (131, 57): -1, (131, first): -factor, (131, 54): factor}
    )
    assert sum(map(abs, stages.values())) == (4 if direct else 42)
    assert {u for a, b in stages for u, _ in (a, b)} == {71, 96, 100, 131, 170, 215}


def check(key, panel, reports):
    words, row = panel
    assert row["start"]["131"][0] == 23 and row["start"]["186"][0] == 2
    pred, succ, rc, edges = TEST["register"](panel)
    past = TEST["R"]["reached"]
    before = past(pred, rc[131, 54])
    assert all(rc[e] in before for path in PATHS for e in path)
    entries = [(i, u) for i, (inc, u) in enumerate(words[170]) if inc]
    i45, _ = entries[44 - row["start"]["170"][0]]
    assert (170, i45) not in past(pred, rc[131, 57])
    assert (170, i45) in past(pred, rc[131, 58])
    received = [u for i, u in entries]
    payers = received[43 - row["start"]["170"][0] : 46 - row["start"]["170"][0]]
    direct = key in ("A", "B")
    assert payers == ([135, 131, 215] if direct else [131, 135, 215])
    first = 56 if key in ("B", "0") else 55
    assert words[131][rc[131, first][1]] == (1, 170)
    paths(rc, set(edges), direct, first)

    # Both directions of the passive exchange. All the tested reports
    # exceed the opening credit, so post-cut ancestry suffices.
    def verify(reader, source, i):
        e = rc[reader, i]
        past = TEST["R"]["reached"](pred, e)
        n = sum(words[v][j][0] for v, j in past if v == source)
        assert n > 0
        observed = reports[str(reader)][i - row["start"][str(reader)][0] - 1]
        assert n + row["start"][str(source)][0] == observed
        return observed

    m = verify(186, 131, 10)
    assert m == {"A": 55, "B": 56, "0": 58, "5": 57, "14": 59}[key]
    assert direct == (m in (55, 56))
    answer = 70 if m in (57, 59) else 68
    assert verify(131, 186, answer - 1) == 8 and verify(131, 186, answer) == 11
    assert verify(186, 131, 13) < answer <= verify(186, 131, 14)
    assert verify(131, 186, 70) == (13 if key in ("A", "B") else 11)
    i = rc[131, answer][1]
    assert words[131][i : i + 2] == (
        ((1, 170), (0, 168)) if answer == 68 else ((1, 96), (0, 96))
    )
    if key not in ("A", "14"):
        return
    basis = {}
    path, root = CLOSE["forest"](edges, basis)
    CLOSE["fit"](pred, succ, edges, path, root, signs=(0,))

    def gap(i, j):
        a, b = rc[131, i], rc[131, j]
        assert root[a] == root[b] and a[1] < b[1]
        return RET["add"](path[b], path[a], -1)

    def duration(i, j):
        d = gap(i, j)
        rounds, rem = divmod(sum(d.values()), 2)
        assert not rem and rounds > 0
        assert not RET["reduce_row"](RET["add"](d, RET["R"], -rounds), basis)
        return rounds

    ticks = sorted(i for v, i in rc if v == 131 and i <= 67)
    durations = {(i, j): duration(i, j) for i, j in pairwise(ticks)}
    assert (durations[55, 56], durations[56, 57], durations[57, 58]) == (
        (1, 2, 1) if direct else (1, 1, 2)
    )
    assert all(verify(131, 186, i) == 5 for i in range(54, 59))
    return durations


def main():
    prior = READ["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    pairs = RET["archive"](
        "pairs.json", "fd6e8cd365c0301022df811c2b5970a2e1d51619da6393420245aec57f95558e"
    )
    panels = list(TEST["R"]["H"]["panels"]())
    refs = {"A": panels[2], "B": panels[3]}
    refs.update({str(k): p for k, p in TEST["extra"](panels[2])})
    assert set(prior) == set(pairs) == {"0", "1"}
    for mode, records in prior.items():
        traces = pairs[mode]["186-131"]
        durations = {}
        for key in RET["CASES"]:
            panel = READ["panel"](records[key], refs[key], mode == "1", key)
            durations[key] = check(key, panel, traces[key])
        # A and +14 are continuations of the same opening.
        signed = records["A"]["words"]["131"]
        assert len(bytes.fromhex(signed)) == 94
        assert records["14"]["words"]["131"].startswith(signed)
        a, b = (traces[k]["131"] for k in ("A", "14"))
        assert a[: 67 - 23] == b[: 67 - 23] and (a[68 - 24], b[68 - 24]) == (11, 8)
        assert durations["A"].keys() == durations["14"].keys()
        assert min(
            t for t in durations["A"] if durations["A"][t] != durations["14"][t]
        ) == (56, 57)
        print(
            "Priority",
            mode,
            "five round comparisons and the early split at 131 verified.",
        )
    assert 23 * Fraction(1, 30) + 2 * Fraction(1, 10) < 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
