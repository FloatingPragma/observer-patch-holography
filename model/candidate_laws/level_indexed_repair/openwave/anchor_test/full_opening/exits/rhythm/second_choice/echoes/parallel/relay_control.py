"""Can observer 6369 change the return bit privately? See RELAY_CONTROL.md."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
LAB = R["LAB"]
S = R["S"]
A, B = 6118, 6369
sink, links, hand, book, paths, _ = run_path(str(S / "first_response.py"))["inputs"]()
assert links[A] == [5873, B, 5877] and links[B] == [sink, sink, A]
assert (hand[A] + sum(book[A][:3])) % 3 == 0 and (hand[B] + sum(book[B][:3])) % 3 == 2


def cases():
    allcuts = Counter()
    chosen = []
    for h, p in sorted(paths.items()):
        assert h != B
        for k, i in enumerate(t for t, v in enumerate(p) if v == A):
            if i == 0:
                continue
            assert p[:i].count(B) == (k + 1) // 3
            allcuts[h == A, k] += 1
            if k in (3, 4):
                chosen.append((h, k, i))
    assert sum(allcuts.values()) == 89 and len(chosen) == 13
    return chosen


def acquire():
    sys.path.insert(0, str(LAB["LAW"]))
    from continuation import reserve, advance_reserved
    from opening import prepare
    from engine import Settlement

    rows = []
    for rev in (False, True):
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        joint = {732: 8192, 2124: 8192}
        assert op.sink == sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        base = reserve(Settlement(op).advance(), joint)
        advance_reserved(base, joint)
        assert all(
            int(base.credit[v]) == sum(book[v][3:])
            and list(base.sent[v]) == book[v][:3]
            and base.stock[v] == 1
            for v in links
        )
        start = base.credit + base.debit
        for h, k, cut in cases():
            p = paths[h]
            earlier = None
            for extra in (0, 1, 2):
                b = reserve(base, [h, A] + [B] * extra)
                advance_reserved(b, [h], limit=0)
                messages = []
                for u, v in zip(p[:cut], p[1 : cut + 1], strict=True):
                    assert b.stock[u] == 2 and links[u][b.hand[u]] == v
                    if v == A:
                        messages.append(
                            [
                                u,
                                int(b.mask[u]),
                                *b.known[u].tolist(),
                                *b.page[u].tolist(),
                            ]
                        )
                    visits = 1 + int(b.progress[0] % 2 != u % 2)
                    advance_reserved(b, [B] * extra if u == B else [], limit=visits)
                    assert b.stock[u] == 1 and b.stock[v] == 2
                assert b.debit[A] - base.debit[A] == k and b.hand[B] == extra
                journal = list(b.journal(A))
                if earlier is None:
                    earlier = journal
                assert journal == earlier
                grants = [
                    ev["grantsSincePrevious"]
                    for ev in list(b.journal(B))[int(start[B]) + 1 :]
                    if "grantsSincePrevious" in ev
                ]
                assert grants == ([[extra]] if extra else [])
                before = [b.words(v)[start[v] :].tobytes().hex() for v in (A, B)]
                advance_reserved(b, [A])
                assert b.settled and not b.remaining
                after = [b.words(v)[start[v] :].tobytes().hex() for v in (A, B)]
                rows.append([rev, h, k, extra, before, messages, after])
        print(rev, len(rows), flush=True)
    return rows


DIGEST = "bd24c24a1b55fc7339851d2175b0c90656faf505ae78c7e049bf651983254726"


def check():
    data = R["archive"]("relay_control.json.gz", DIGEST)
    for rev in (False, True):
        slots = sorted(links[A], reverse=rev)
        for_k = Counter()
        for h, k, cut in cases():
            p = paths[h]
            early = None
            answers = []
            for extra in (0, 1, 2):
                r, q, j, n, before, messages, after = next(data)
                assert (r, q, j, n) == (rev, h, k, extra)
                word, relay = map(bytes.fromhex, before)
                w, t = map(bytes.fromhex, after)
                assert w.startswith(word) and t.startswith(relay)
                assert all(248 <= s <= 253 for s in w + t)
                if early is None:
                    early = (word, messages)
                assert early == (word, messages)
                payers = [p[i - 1] for i in range(1, cut + 1) if p[i] == A]
                assert (
                    [z[0] for z in messages]
                    == payers
                    == [slots[x - 251] for x in word if x >= 251]
                )
                assert all(len(z) == 14 and z[1] == 31 for z in messages)
                assert [x - 248 for x in word if x < 251] == [i % 3 for i in range(k)]
                assert relay == bytes([251, 250, 248, 249][: 2 + n])
                assert t[len(relay) : len(relay) + 2] == bytes([251, 248 + n])
                assert links[B][n] == (A if n == 2 else sink)
                a = w[len(word) :]
                assert a[:2] == bytes(248 + v % 3 for v in (k, k + 1))
                assert B in (links[A][k % 3], links[A][(k + 1) % 3])
                stop = next((i for i, x in enumerate(a[2:], 2) if x < 251), len(a))
                heard = any(slots[x - 251] == B for x in a[2:stop])
                assert heard == (extra == 2)
                answers.append("yes" if heard else "no" if stop < len(a) else "open")
            assert (
                answers[:2] in (["open", "open"], ["no", "no"]) and answers[2] == "yes"
            )
            for_k[k, answers[0]] += 1
        print("Reversed", rev, for_k)
        assert for_k == Counter(
            {(3, "open"): 5, (3, "no"): 4, (4, "open"): 2, (4, "no"): 2}
        )
    assert next(data, None) is None


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. --record only writes a missing archive.")
    if sys.argv[1:]:
        raw = json.dumps(acquire(), separators=(",", ":")).encode()
        print(len(raw), sha256(raw).hexdigest())
        dest = HERE / "relay_control.json.gz"
        if sys.argv[1] == "--record":
            with dest.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(dest.read_bytes()) == raw
    check()
