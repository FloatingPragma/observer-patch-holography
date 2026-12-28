"""Check six directed exchanges and the reply emissions that can carry each return."""

import argparse
from itertools import permutations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from read import CUT, MATERIAL, after_source, book, incidence, load  # noqa:E402

ANCHORS = {312: (259, 1, 679), 444: (381, 1, 683), 724: (641, 1, 633)}


def read(parts, byhome, words, trial, caller, peer):
    rec, _, _, paid, got, edges, _ = parts
    labels = bytearray(len(rec))
    for h, indices in byhome.items():
        assert len(words[h]) == len(indices)
        for i, w in zip(indices, words[h]):
            labels[i] = w >> 3
    for t, i in got.items():
        assert labels[i] == labels[paid[t]]
    events = trial["armed"]
    additions = {(e["home"], e["after"]): int(bit) for bit, e in events.items()}
    for h, rr in byhome.items():
        mask = 0
        for i in rr:
            _, e, _, op, t, _ = rec[i]
            b = labels[i]
            if op < 3:
                assert b == mask
            else:
                mask |= b
            mask |= additions.get((h, e), 0)
    if caller is None:
        return None
    start = got[ANCHORS[caller]]
    assert rec[start][1] == events["1"]["trigger"]

    def first(h, op, bit):
        return next(
            (i for i in byhome[h] if (rec[i][3] >= 3) == op and labels[i] & bit), None
        )

    first_send = first(caller, False, 1)
    heard = first(peer, True, 1)
    first_reply = first(peer, False, 2)
    back = first(caller, True, 2)
    if heard is not None:
        assert rec[heard][1] == events["2"]["trigger"]

    def date(i):
        if i is None:
            return None
        h, e, c, _, t, _ = rec[i]
        stage = next(s for s, row in enumerate(trial["stops"]) if row[str(h)][0] >= e)
        return dict(home=h, entry=e, credit=c, ticket=t, stage=stage)

    def origins(copier, target, bit):
        # Among marked issues by the responder, keep direct returns and
        # those followed by a paid path to the returned ticket's issue
        # that does not pass the responder again.
        if target is None:
            return []
        t = rec[target][4]
        final = paid[t]
        allowed = set()
        todo = [final]
        while todo:
            n = todo.pop()
            if n in allowed or rec[n][0] == copier:
                continue
            allowed.add(n)
            todo.extend(edges[1][n])
        return [
            i
            for i in byhome[copier]
            if rec[i][3] < 3
            and labels[i] & bit
            and (rec[i][4] == t or got.get(rec[i][4]) in allowed)
        ]

    possible = origins(peer, back, 2)
    possible_requests = origins(caller, heard, 1)
    assert bool(possible) == (back is not None) and bool(possible_requests) == (
        heard is not None
    )

    def elapsed(i, j):
        if i is None or j is None:
            return None
        return [rec[j][a] - rec[i][a] for a in (1, 2)]

    return dict(
        start=date(start),
        requestIssue=date(first_send),
        requestReceipt=date(heard),
        firstEchoIssue=date(first_reply),
        firstIncomingEcho=date(back),
        elapsed=elapsed(start, back),
        elapsedFromFirstIssue=elapsed(first_send, back),
        firstReplyWait=elapsed(heard, first_reply),
        returnOrigins=[date(i) for i in possible],
        returnOriginWaits=[elapsed(heard, i) for i in possible],
        requestOrigins=[date(i) for i in possible_requests],
    )


def run():
    native = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): r for h, r in native["sites"].items()}
    raw = load(HERE / "signals.json.gz")
    science = load(MATERIAL / "paired-1501.json.gz")
    results = {}
    for m in (10, 11):
        state = after_source(
            sites, book(native["modes"]["location"]["runs"][str(m)]["words"])
        )
        ref = raw[f"{m}/blank"]
        plain = book(ref["words"])
        for h, row in book(science[str(m)]["11+10"]).items():
            assert plain[h][: len(row)] == bytes(w & 7 for w in row)
        parts = incidence(state, plain)
        byhome = {}
        for i, r in enumerate(parts[0]):
            byhome.setdefault(r[0], []).append(i)
        assert read(parts, byhome, plain, ref, None, None) is None
        for h, k in permutations(ANCHORS, 2):
            label = f"{m}/{h}/{k}"
            trial = raw[label]
            words = book(trial["words"])
            assert words.keys() == plain.keys() and trial["stops"] == ref["stops"]
            assert all(bytes(w & 7 for w in v) == plain[u] for u, v in words.items())
            results[label] = read(parts, byhome, words, trial, h, k)
    return results


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    p = HERE / "records.json"
    if args.record:
        p.write_text(data)
    else:
        assert data == p.read_text()
