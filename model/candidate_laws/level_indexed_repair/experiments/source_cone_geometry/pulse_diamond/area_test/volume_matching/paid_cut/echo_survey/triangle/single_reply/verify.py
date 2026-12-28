"""Find the two injected departures and verify the entire finite forward support."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from read import CUT, after_source, book, incidence, load, reachable  # noqa:E402

ANCHORS = {312: (259, 1, 679), 444: (381, 1, 683), 724: (641, 1, 633)}


def read(parts, homes, trial, caller, peer, words, anchors=ANCHORS):
    rec, _, _, paid, got, action, _ = parts
    bits = bytearray(len(rec))
    for h, row in words.items():
        for i, w in zip(homes[h], row, strict=True):
            bits[i] = w >> 3
    for t, i in got.items():
        assert bits[i] == bits[paid[t]]

    def first(home, pred):
        return next((n for n in homes[home] if pred(n)), None)

    start = got[anchors[caller]]
    ask = first(caller, lambda n: rec[n][3] < 3 and n > start)

    def certify(bit, source):
        t = rec[source][4] if source is not None else None
        future = reachable(got[t], action[0]) if t in got else set()
        for target, i in paid.items():
            assert bool(bits[i] & bit) == (target == t or i in future)

    certify(1, ask)
    hear = first(peer, lambda n: rec[n][3] >= 3 and bits[n] & 1)
    reply = first(peer, lambda n: hear is not None and n > hear and rec[n][3] < 3)
    certify(2, reply)
    back = first(caller, lambda n: rec[n][3] >= 3 and bits[n] & 2)
    direct = first(
        caller, lambda n: rec[n][3] >= 3 and rec[n][4][0] == peer and bits[n] & 2
    )
    assert not any(b & ~3 for b in bits)

    def date(n):
        if n is None:
            return None
        h, e, c, op, t, _ = rec[n]
        stage = next(s for s, v in enumerate(trial["stops"]) if v[str(h)][0] >= e)
        return dict(
            home=h,
            entry=e,
            credit=c,
            ticket=t,
            doorOrReceiveSlot=op if op < 3 else op - 3,
            stage=stage,
        )

    def diff(x, y):
        if x is None or y is None:
            return None
        return [rec[y][j] - rec[x][j] for j in (1, 2)]

    return dict(
        start=date(start),
        requestIssue=date(ask),
        requestReceipt=date(hear),
        replyIssue=date(reply),
        returnReceipt=date(back),
        returnFromPeer=date(direct),
        elapsed=diff(start, back),
        replyWait=diff(hear, reply),
        firstRequestImmediatePeer=rec[got[rec[ask][4]]][0] if ask is not None else None,
        firstReplyImmediatePeer=rec[got[rec[reply][4]]][0]
        if reply is not None
        else None,
    )


def run():
    raw = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): r for h, r in raw["sites"].items()}
    data = load(HERE / "signals.json.gz")
    original = load(HERE.parent / "signals.json.gz")
    old = json.loads((HERE.parent / "records.json").read_text())
    out = {}
    for m in (10, 11):
        state = after_source(
            sites, book(raw["modes"]["location"]["runs"][str(m)]["words"])
        )
        plain = book(data[f"{m}/blank"]["words"])
        assert plain == book(original[f"{m}/blank"]["words"])
        parts = incidence(state, plain)
        homes = {}
        for i, r in enumerate(parts[0]):
            homes.setdefault(r[0], []).append(i)
        for key, trial in data.items():
            fields = key.split("/")
            if len(fields) != 3 or int(fields[0]) != m:
                continue
            h, k = map(int, fields[1:])
            words = book(trial["words"])
            assert words.keys() == plain.keys() and all(
                bytes(w & 7 for w in row) == plain[u] for u, row in words.items()
            )
            assert all(
                [a[str(u)] for u in ANCHORS] == [b[str(u)] for u in ANCHORS]
                for a, b in zip(
                    trial["stops"], original[f"{m}/blank"]["stops"], strict=True
                )
            )
            r = read(parts, homes, trial, h, k, words)
            if k in ANCHORS:
                v = old[key]
                for a, b in (
                    ("requestIssue", "requestIssue"),
                    ("requestReceipt", "requestReceipt"),
                    ("replyIssue", "firstEchoIssue"),
                    ("returnReceipt", "firstIncomingEcho"),
                ):
                    r0 = r[a]
                    v0 = v[b]
                    r[a + "MatchesEarlierTicketAndDate"] = (
                        r0 is v0 is None
                        or r0 is not None
                        and v0 is not None
                        and all(r0[i] == v0[i] for i in ("home", "entry", "credit"))
                        and list(r0["ticket"]) == v0["ticket"]
                    )
            else:
                assert r["firstRequestImmediatePeer"] == k
            out[key] = r
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    text = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    p = HERE / "records.json"
    if args.record:
        p.write_text(text)
    else:
        assert p.read_text() == text
