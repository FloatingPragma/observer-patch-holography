"""Read preparation receipts first and predict the remaining trail. See LOOP_WORK.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE / "crossing_return.py"))
L, R = X["L"], X["R"]
A = L["CHECK"]["A"]


def archive(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def receipts(slots, pre):
    for step in pre:
        for v, word in L["unpack"](step).items():
            for code in word:
                k = code % 8
                if k >= 3:
                    yield slots[v][k - 3], v


def balance(edges):
    out = Counter(u for u, v in edges)
    out.subtract(v for u, v in edges)
    return {u: n for u, n in out.items() if n}


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    _, links, hand, _, loads, _, stored = R["A"]["load"]()
    panel = archive(R["CROSS_FILE"], X["DIGEST"])
    controls = archive(HERE / "aperture.json.gz", A["DIGEST"])
    assert [rev for rev, _ in stored] == [False, True]
    for (rev, trials), (flag, data), (key, arms) in zip(
        stored, panel, controls, strict=True
    ):
        assert rev == flag == key
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        low = A["start"](links, hand, loads, trials, "low", False)
        ref = list(pairwise(A["path"](links, *low, 2893)))
        assert len(ref) == len(set(ref)) == 91 and ref[-1][1] == 3422
        assert [e for e in ref if e[::-1] not in ref] == ref[-3:]
        advance, examine, _ = X["readers"](links, slots, loads, low, rev)
        common, donors, early = data
        base = advance(low, R["common"](), common)
        assert {u for u, _ in receipts(slots, common)}.isdisjoint(u for u, _ in ref)

        def compare(state, pre, trial):
            # Forecast only from low, the laboratory cuts and receiver reports.
            seen = list(receipts(slots, pre))
            paid = Counter(seen)
            assert 3422 in state[1]
            removed = {edge for edge in ref if paid[edge]}
            assert not balance(removed) and all(e[::-1] in removed for e in removed)
            rest = [edge for edge in ref if edge not in removed]
            assert rest[0][0] == 2893 and rest[-1][1] == 3422
            assert all(a[1] == b[0] for a, b in pairwise(rest))
            # Smaller panel-specific detector. Local order at 3253 only.
            senders = tuple(u for u, v in seen if v == 3253)
            n = {(): 91, (3436,): 89, (3074, 3436): 81, (3434, 3436, 3074): 3}[senders]
            phases = tuple((state[0][u] - low[0][u]) % 3 for u in (3253, 2893))
            assert (
                len(rest)
                == n
                == {(0, 0): 91, (1, 0): 89, (2, 0): 81, (0, 2): 3}[phases]
            )
            jobs, _, path = examine(state, pre, trial)
            assert list(pairwise(path)) == rest
            return jobs, n, removed, sum(paid[e] for e in ref)

        totals, over = Counter(), {}
        for h, step, trial in donors:
            state = advance(base, [[h]], [step])
            jobs, n, removed, raw = compare(state, [*common, step], trial)
            assert jobs.keys() == (loads - base[1]) | {4230} and jobs[4230] == 4027
            if h in (4230, 2279, 3633):
                assert (
                    len(list(receipts(slots, [step])))
                    == {4230: 0, 2279: 21, 3633: 61}[h]
                )
            if h == 3633:
                assert removed == {(3253, 3436), (3436, 3253)}
            if h in (2279, 4230):
                assert not removed
            if raw != len(removed):
                over[h] = raw
            totals[n] += 1
        assert totals == {91: 42, 89: 3, 81: 90, 3: 74} and over == {2414: 90, 2573: 93}
        extra = Counter()
        for j, arm, pre, trial in early:
            state = advance(low, R["common"](tuple(arm), j), pre)
            extra[compare(state, pre, trial)[1]] += 1
        assert extra == {91: 8, 81: 12}

        # When the terminal fills, the overlap itself carries a net payment.
        [outside] = [rows for name, after, rows in arms if name == "low" and not after]
        joined = Counter()
        for row in outside:
            route = A["path"](links, *low, row[0])
            if route[-1] == 3422:
                A["read"](links, rev, route, row)
                shared = set(ref).intersection(pairwise(route))
                assert balance(shared) == {3062: 1, 3422: -1}
                joined[len(shared)] += 1
        assert joined == {4: 3, 90: 7}
        print(rev, "donors", totals, "early", extra, "same terminal", joined)


if __name__ == "__main__":
    check()
