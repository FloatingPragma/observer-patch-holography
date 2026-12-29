"""Three outside observers survey the two steerable exits on the same continuing bank."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CONT = run_path(str(HERE.parent.parent / "continuation.py"))
S = CONT["S"]
SERVICE = CONT["ACQ"]["TRI"]["PAIR"]["NATIVE"]
DOSE = 40


def acquire(level, width=None):
    cold, ids, sites, _ = CONT["mounting"](level, width)
    names = {idx: name for name, idx in ids.items()}
    rows = {}
    roster = {}
    ring, rim = sites[:6], sites[6:12]

    def entries(b, start):
        raw = SERVICE["delta"](b, start)
        for name in raw:
            u = int(name)
            i = ids[u]
            peers = (
                [names.get(int(v)) for v in b.near[i]],
                [names[int(v)] for v in b.priority[i] if v >= 0],
            )
            assert roster.setdefault(name, peers) == peers
        return raw

    def phase(b, grants):
        funds = [ids[u] for u in grants]
        child = S.reserve(b, funds)
        start = SERVICE["counts"](child)
        S.advance_reserved(child, funds)
        assert child.settled
        return child, entries(child, start)

    for i in (3, 4):
        o = rim[i]
        x, y = sites[12 + 2 * i : 14 + 2 * i]

        def neighbors(u):
            return {names[int(v)] for v in cold.near[ids[u]] if int(v) in names}

        left = neighbors(x) - {o}
        right = neighbors(y) - {o}
        probes = {o, x, y} | left | right
        opposite = [
            (a, k, b)
            for a in left
            for b in right
            for k in neighbors(a) & neighbors(b) - {x, y, o}
        ]
        assert len(opposite) == int(level == 202 or i == 3)
        if opposite:
            a, k, b = opposite[0]
            cycle = [o, x, a, k, b, y]
            probes.update(cycle)
        else:
            cycle = []
        # The bidder's three actual doors on separate copies certify the
        # presence or absence of a short alternate route.
        survey = {}
        for u in sorted(probes):
            b = S.reserve(cold, {ids[u]: 4})
            S.advance_reserved(b, {ids[u]: 4}, limit=0)
            start = SERVICE["counts"](b)
            assert SERVICE["mounted"](b, [ids[u]] * 3) == 0
            survey[u] = entries(b, start)
        cases = {}
        for second in (0, 1):
            pre, prior = phase(cold, [ring[7 - i]] * (2 * second))
            for early in (0, 1):
                ready, prep = phase(pre, [o] * (1 + early))
                for current in (0, 1):
                    bank, science = phase(ready, [ring[i]] * (2 * current))
                    case = dict(
                        prior=prior, prep=prep, science=science, calibrations=[]
                    )
                    if cycle:
                        fill = []
                        costs = []
                        for u in cycle:
                            start = SERVICE["counts"](bank)
                            test = S.reserve(bank, {ids[u]: 2})
                            for granted in range(3):
                                result = SERVICE["mounted"](test, [ids[u]])
                                if result == 0:
                                    break
                                assert result == 8 and granted < 2
                                S.advance_reserved(test, [ids[u]], limit=0)
                            assert granted in (1, 2)
                            costs.append([granted, entries(test, start)])
                            if granted == 2:
                                fill.append(u)
                        survey_base, empty = phase(bank, fill)
                        assert not empty
                        case.update(fills=fill, costs=costs)
                        for source in cycle:
                            b = S.reserve(survey_base, {ids[source]: 2 * DOSE})
                            dirs = {u: int(b.hand[ids[u]]) for u in cycle}
                            runs = []
                            for _ in range(2):
                                seq = []
                                for dose in range(DOSE):
                                    u = source
                                    while u in dirs:
                                        k = dirs[u]
                                        seq.append(ids[u])
                                        dirs[u] = (k + 1) % 3
                                        u = names.get(int(b.near[ids[u], k]))
                                start = SERVICE["counts"](b)
                                S.advance_reserved(b, {ids[source]: DOSE}, limit=0)
                                assert SERVICE["mounted"](b, seq) == 0
                                assert all(b.stock[ids[u]] == 1 for u in cycle)
                                runs.append(entries(b, start))
                            case["calibrations"].append(runs)
                    cases[f"{second}/{early}/{current}"] = case
        rows[i] = dict(o=o, x=x, y=y, cycle=cycle, survey=survey, cases=cases)
    return dict(sites=sites, roster=roster, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the missing archive.")
    big = acquire(202, 4)
    assert big == acquire(202, 6)
    raw = json.dumps(
        {202: big, 1: acquire(1)}, sort_keys=True, separators=(",", ":")
    ).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Replayed nominal and blank steering preparations at both physical collars and on complete Level 1."
    )
