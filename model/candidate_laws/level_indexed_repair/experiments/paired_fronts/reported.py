"""A receiver predicts a future distant mark from the first six delivered reports."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
S = runpy.run_path(str(HERE / "silence.py"))
PLAN = S["PLAN"]


def forecast(reports):
    """Trained on a regular side arm. Only the six received marks are available."""
    assert len(reports) == 6
    return {3: 4, 6: 3}.get(reports[-1])


def past_credit(logs, receiver, count):
    """Enumerate the bilateral payment past at the first count receipt cuts."""
    issued = {(a, b, j): (i, bits) for u, book in logs.items()
              for i, (a, b, j, bits) in enumerate(book) if a == u}
    visited = Counter()
    credit = Counter()

    def include(u, end):
        # Extend only the newly included portion at each home.
        start = visited[u]
        if start >= end:
            return
        visited[u] = end
        for a, b, j, bits in logs[u][start:end]:
            if b == u:
                credit[u] += 1
                where, payload = issued[a, b, j]
                assert payload == bits
                include(a, where)

    rows = []
    for i, ticket in enumerate(logs[receiver]):
        if ticket[1] == receiver:
            include(receiver, i+1)
            rows.append(credit.copy())
            if len(rows) == count:
                return rows
    raise AssertionError("Missing receipt cut")


def check():
    with gzip.open(HERE / "reported.json.gz") as f:
        cases = json.load(f)
    counts = Counter()
    for data, (base, prior) in zip(cases, S["trials"](), strict=True):
        for k in ("law", "options", "origin", "roster", "priority"):
            assert data[k] == prior[k]
        o, arms = data["origin"], data["arms"]
        assert arms == PLAN["extend_arms"](base)
        settings = [(m, j) for m in (False, True) for j in range(3)]
        prefix = None
        for row, setting in zip(data["rows"], settings, strict=True):
            missing, probe, _, raw, reports = row
            assert (missing, probe) == setting
            # Freeze every answer before decoding any of O's later marks.
            predictions = [forecast(front[:6]) for _, _, (front, _) in reports]
            logs = S["words_at"](base, data, raw)
            local = S["local"](o, logs[o])
            stop, = [idx for idx, cr, _, _ in local.values() if cr == 6]
            if prefix is None:
                prefix = logs[o][:stop+1]
            assert logs[o][:stop+1] == prefix
            assert not any(bits & 8 for *_, bits in prefix)
            cuts = past_credit(logs, o, 6)
            first = next(t for t in local.values() if t[3] & 8)
            p = arms[probe][1][0]
            direct = next(n for (v, n), t in local.items() if v == p and t[3] & 8)
            S["compare_issue"](logs, p, o, direct)
            expected = 3 if missing else 4
            assert first[2] == local[p, direct][2] == expected
            counts["probes"] += 1
            clocks = [path[2] for _, path in arms]+[arms[probe][0][2], arms[probe][1][-2]]
            for j, (report, clock, prediction) in enumerate(zip(reports, clocks, predictions, strict=True)):
                u, _, (front, back) = report
                assert u == clock and len(front) == len(back) == 12
                assert front[:6] == [cut[u] for cut in cuts]
                stamp = front[5]
                if j < 3:
                    p, side = arms[j][1][:2]
                    ticks = S["return_clock"](o, p, side, logs[p], logs[side])
                    assert stamp == 3*ticks
                    assert prediction == first[2]
                    counts["reading", stamp] += 1
                else:
                    assert stamp == ((5 if missing else 3) if j == 3 else 0)
                    assert prediction == (4 if stamp == 3 else None)
                    counts["control", stamp] += 1
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
