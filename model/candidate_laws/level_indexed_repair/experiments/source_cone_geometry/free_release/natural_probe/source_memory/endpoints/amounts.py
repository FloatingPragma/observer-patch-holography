"""Infer the hidden amount and recipient multiset from the same remote score."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def hypotheses(score, chart, weights, limit):
    terminals = sorted(v for v in weights if v not in chart)
    by_value = defaultdict(list)
    for h in chart:
        by_value[weights[h]].append(h)
    candidates = set()
    if not any(score):
        candidates.add((0, None, None, ()))
    for n in range(1, limit + 1):
        for nout in (n, n - 1):
            for lost in combinations_with_replacement(terminals, nout):
                residual = tuple(
                    x - sum(weights[e][i] for e in lost) for i, x in enumerate(score)
                )
                for caller in chart:
                    dest = tuple(
                        x + n * y
                        for x, y in zip(residual, weights[caller], strict=True)
                    )
                    if nout == n:
                        if not any(dest):
                            candidates.add((n, caller, None, lost))
                    else:
                        for receiver in by_value.get(dest, ()):
                            if receiver != caller:
                                candidates.add((n, caller, receiver, lost))
    return candidates


def truth(words, caller, n, vacancy, chart, sink):
    sent = Counter()
    received = Counter()
    change = Counter({caller: n})
    lost = []
    for home, tape in words.items():
        h = int(home)
        for b in bytes.fromhex(tape):
            op = b % 8
            if op < 3:
                v = chart[h][0][op]
                change[h] -= 1
                if v == sink:
                    lost.append((h, op))
                else:
                    sent[h, v, b // 8] += 1
            else:
                assert op < 6
                received[chart[h][1][op - 3], h, b // 8] += 1
                change[h] += 1
    assert sent == received and all(
        v == 0 or (k == vacancy and v == 1) for k, v in change.items()
    )
    assert n == len(lost) + change[vacancy]
    return (
        n,
        caller if n else None,
        vacancy if change[vacancy] else None,
        tuple(sorted(lost)),
    )


def verify(level):
    base = R["load"](HERE.parent / "books.json.gz")[level]
    chart = {int(h): row for h, row in base["chart"].items()}
    sink = base["sink"]
    edges, weights = R["constants"](
        chart, sink, R["load"](HERE / "scores.json.gz")[level]
    )
    data = R["load"](HERE / "amounts.json.gz")[level]
    for b in data["trials"]:
        cuts = [R["LAB"]["survey"](x, chart, sink) for x in b["surveys"]]
        score = R["survey_score"](edges, weights, *cuts, ())
        candidates = hypotheses(score, chart, weights, 3)
        actual = truth(
            b["clearance"], b["caller"], b["count"], data["vacancy"], chart, sink
        )
        assert candidates == {actual}
        print(
            level,
            "actual",
            actual,
            "possible amounts",
            sorted({m[0] for m in candidates}),
            "complete alternatives",
            len(candidates),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in ("1", "2"):
        verify(level)
