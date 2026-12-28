"""Read paid clock reports at all stations in the two matched endpoint histories."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve
from engine import Settlement, prepare


def sample(parent, witness):
    starts = parent.debit + parent.credit
    limits = {int(u): len(bytes.fromhex(b["words"])) for u, b in witness["cut"].items()}
    grants = {int(u): v for u, v in witness["admissions"].items()}
    run = reserve(parent, list(grants))
    advance_reserved(run, [u for u, v in grants.items() if starts[u] == v], limit=0)
    logs = {int(u): [] for u in np.flatnonzero(parent.a.active)}
    while any(len(logs[u]) < n for u, n in limits.items()):
        assert not run.settled
        prev = run.debit + run.credit
        prior = run.known.copy()
        credits = run.credit.copy()
        advance_reserved(run, limit=1)
        curr = run.debit + run.credit
        for u in np.flatnonzero(curr > prev):
            retained = prior[u].copy()
            credit = int(credits[u])
            for i in range(prev[u], curr[u]):
                word = int(run.words(u)[i])
                op = word & 7
                if op < 3:
                    carried = prior[u]
                else:
                    payer = run.priority[u, op - 3]
                    # Payers and recipients occupy opposite lanes in one native half.
                    carried = prior[payer]
                    retained = np.maximum(carried, retained)
                    credit += 1
                    if u in (0, run.a.bea):
                        retained[int(u == run.a.bea)] = credit
                if i < starts[u] + limits.get(u, 0):
                    logs[u].append(
                        dict(
                            entry=i + 1,
                            credit=credit,
                            word=word,
                            carried=carried.tolist(),
                            retained=retained.tolist(),
                        )
                    )
            assert credit == run.credit[u] and np.array_equal(retained, run.known[u])
        for u, entry in grants.items():
            if prev[u] < entry <= curr[u]:
                assert entry == curr[u] and run.remaining[u] == 1
                advance_reserved(run, [u], limit=0)
    for u, limit in limits.items():
        assert len(logs[u]) == limit
        assert (
            bytes(r["word"] for r in logs[u]).hex() == witness["cut"][str(u)]["words"]
        )
    return logs


def first_difference(left, right, fields):
    for a, b in zip(left, right, strict=True):
        if any(a[k] != b[k] for k in fields):
            return {"exchanged": a, "direct": b}
    return None


def compare(data):
    parent = Settlement(prepare(level=0, seed=1777, placement=1, stock=4)).advance()
    assert parent.fingerprint() == data["opening"] and parent.a.bea == 11
    cases = {w["kind"]: w for arm in data["arms"] if (w := arm["targetWitness"])}
    ex, direct = (sample(parent, cases[k]) for k in ("exchange", "direct"))
    assert ex.keys() == direct.keys() and len(ex) == 38
    changes = {name: {} for name in ["compact", "carriedClock", "retainedClock"]}
    last_marks = {}
    for u in ex:
        assert len(ex[u]) == len(direct[u])
        if ex[u] and ex[u][-1]["retained"] != direct[u][-1]["retained"]:
            last_marks[str(u)] = dict(exchanged=ex[u][-1], direct=direct[u][-1])
        for name, columns in [
            ("compact", ["word"]),
            ("carriedClock", ["carried"]),
            ("retainedClock", ["retained"]),
        ]:
            diff = first_difference(ex[u], direct[u], columns)
            if diff is not None:
                changes[name][str(u)] = diff
    count = sum(map(len, ex.values()))
    readers = [u for u in ex if ex[u]]
    assert count == 64 and len(readers) == 17
    assert set(changes["compact"]) == {"5", "8"}
    return dict(
        scope="Least joint causal past through entries 205 at 0 and 189 at 8. Two grants, one at each source. Compare each station at the same local entries, beginning with the identical settled opening.",
        receivingClockOwners=[0, 11],
        entries=count,
        activeStations=len(ex),
        stationsWithNewEntries=readers,
        firstDifferences=changes,
        distinctClockAtJointCut=last_marks,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = compare(json.loads((HERE / "direct.json").read_text()))
    encoded = json.dumps(out, indent=2) + "\n"
    path = HERE / "clock-witnesses.json"
    if args.write:
        path.write_text(encoded)
    else:
        assert path.read_text() == encoded
    print({k: sorted(map(int, v)) for k, v in out["firstDifferences"].items()})
