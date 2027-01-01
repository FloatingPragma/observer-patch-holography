"""Forecast V's next report from a separate observer and the caller's name."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE / "native.py"))
U, V = N["U"], N["V"]
P = N["P"]
D = N["archive"]()["14"]
R = D["roster"]
(SOURCE,) = (int(k) for k in R if k.endswith("788037"))
DIGEST = "0a98056aca64bd36092c964d6bc5efb66ee6e926b4917b24d13e834ec710c405"


def previous(arm):
    old = P["C"]["PANEL"]["cases"][arm]["formation"]
    early = D["cases"][arm][0]
    return {
        int(k): bytes.fromhex(old.get(k, "") + early.get(k, ""))
        for k in old.keys() | early.keys()
    }


def next_door(tapes):
    out = {}
    for i, tape in tapes.items():
        orders = [b for b in tape if b < 3]
        if orders:
            out[i] = (orders[-1] + 1) % 3
    return out


def acq():
    import numpy as np

    out = {}
    menus = {}

    def survey(arm, done, mesh, loc, reverse):
        from continuation import reserve, advance_reserved

        words = previous(arm)
        offers = {}
        for i in sorted(words.keys() - next_door(words).keys()):
            x = loc(i)
            test = reserve(done, [x])
            advance_reserved(test, [x], limit=0)
            while not test.settled and test.debit[x] == done.debit[x]:
                test.advance(limit=1, reverse=reverse)
            assert (
                test.debit[x] == done.debit[x] + 1 and test.credit[x] == done.credit[x]
            )
            offers[str(i)] = int(test.words(x)[-1])
        assert out.setdefault("bids", offers) == offers
        entry = done.credit + done.debit
        v = loc(V)
        trials = {}
        for i in sorted(words):
            x = loc(i)
            trial = reserve(done, [x])
            advance_reserved(trial, [x], reverse=reverse)
            assert trial.settled and not trial.remaining and trial.stock[mesh.sink] == 0
            after = trial.debit + trial.credit
            books = {}
            for q in np.flatnonzero(after != entry):
                j = int(q)
                h = str(2 * mesh.names[j // 2] + j % 2)
                books[h] = trial.words(j)[int(entry[j]) : int(after[j])].tobytes().hex()
                if h not in R:
                    incoming = [
                        2 * mesh.names[int(k) // 2] + int(k) % 2
                        for k in mesh.priority[j]
                        if k >= 0
                    ]
                    assert menus.setdefault(h, incoming) == incoming
            reports = trial.front[
                1, int(done.credit[v]) : int(trial.credit[v])
            ].tolist()
            assert out.setdefault("jobs", {}).setdefault(str(i), books) == books
            trials[str(i)] = reports
        assert out.setdefault(arm, trials) == trials

    base = N["acquire"](visit=survey)
    assert base == json.loads((HERE / "marks.json").read_text())
    out["incoming"] = menus
    for observer in (SOURCE, 61):
        panel = N["acquire"](viewer=observer)
        out[str(observer)] = {arm: panel[arm][0] for arm in panel}
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


def predict(doors, caller):
    shifts = Counter()
    path = [caller]
    receipts = defaultdict(bytearray)
    now = caller
    while now in doors:
        move = (doors[now] + shifts[now]) % 3
        shifts[now] += 1
        nxt = R[str(now)]["doors"][move]
        receipts[now].append(move)
        if nxt in doors:
            receipts[nxt].append(3 + R[str(nxt)]["incoming"].index(now))
        now = nxt
        path.append(now)
    return path, {str(k): w.hex() for k, w in receipts.items()}


def check():
    raw = gzip.decompress((HERE / "menu.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    d = json.loads(raw)
    if sys.argv[1:]:
        assert acq() == raw
    a, b = previous("paid"), previous("blank")
    assert a[61] == b[61] and a[V] == b[V] and len(a) == 453
    assert (
        a.keys() == b.keys()
        and set(map(str, a))
        == d["jobs"].keys()
        == d["paid"].keys()
        == d["blank"].keys()
    )
    assert len(a[61]) == 33 and len(a[V]) == 3
    known = next_door(a)
    assert known == next_door(b) and len(known) == 409
    assert d["bids"] == {str(i): 0 for i in a.keys() - known.keys()}
    doors = known | {int(k): v for k, v in d["bids"].items()}

    earlier = {}
    gains = {}
    for arm, tapes, high, count in (("paid", a, 103, 142), ("blank", b, 102, 133)):
        words = {str(k): v.hex() for k, v in tapes.items()}
        for peer in (SOURCE, 61, V):
            last = {}
            pair = P["witness"](R, words, (U, peer), last)
            if peer != V:
                assert pair == d[str(peer)][arm]
            if peer == SOURCE:
                assert len(pair[1]) == count and pair[1][-1] == high
            if peer == 61:
                assert len(pair[1]) == 17 and pair[1][-3:] == [100, high, high]
                gains[arm] = pair[1][15] - pair[1][14]
            if peer == V:
                assert pair == [[0] * 105, [94, 97]]
                earlier[arm] = last

    size = 0
    observed = Counter()
    seen = set()
    avoided = Counter()
    old = Counter()
    for i in sorted(a):
        path, signed = predict(doors, i)
        k = str(i)
        size += len(path) - 1
        target = path[-1]
        seen.add(target)
        # For a new endpoint the only unknown is its inlet slot.
        t = str(target)
        slots = R[t]["incoming"] if t in R else d["incoming"][t]
        signed[t] = bytes([3 + slots.index(path[-2])]).hex()
        assert signed == d["jobs"][k]
        hits = path[1:].count(V)
        assert hits <= 1
        signal = False
        if hits:
            assert 61 not in path
            prefix = path[: path.index(V, 1) + 1]
            assert U not in prefix and 61 not in prefix and signed[str(V)] == "0401"
            signal = 8 in prefix
            if SOURCE not in prefix:
                avoided[signal] += 1
            if all(j in known for j in prefix[:-1]):
                old[signal] += 1
        observed[hits, signal] += 1
        for arm in ("paid", "blank"):
            expected = []
            if hits:
                increase = 3 + signal * gains[arm]
                expected = [97 + increase]
                # Independent check from the U mark on each visited payer.
                assert max(earlier[arm][j] for j in prefix) == expected[0]
            assert expected == d[arm][k]
    assert size == 18384 and len(seen) == 44
    assert observed == {(0, False): 361, (1, False): 53, (1, True): 39}
    assert old == {False: 53, True: 38} and avoided == {False: 53, True: 7}
    print(
        "453 callers. V receives 92 reports. 39 use the earlier gain at 61. Seven of those avoid C."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit(
            "Enable assertions. Use --acquire to repeat the native purchases."
        )
    check()
