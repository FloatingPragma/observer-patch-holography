"""One gated bit on the same ternary sector. See BIT.md."""

from collections import Counter
from hashlib import sha256
from gzip import compress, decompress
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
LAB = R["LAB"]
A = R["A"]
S = R["S"]
T = run_path(str(HERE.parent / "transfer.py"))
P = run_path(str(S / "first_response.py"))
sink, links, hand, book, paths, _ = P["inputs"]()
start = T["INITIAL"]
Y = [A, 4945, 4724, 4945, 5166, 4945, A]


def group(p):
    if p.count(A) < 6:
        return None
    m = []
    for j in (1, 4):
        x, y = R["arms"](p, A, j)
        if x[1] != 4947 or y != Y or not R["disjoint"](x, y):
            return None
        m.append((len(x) - 1) // 2)
    if tuple(m) in ((1, 1), (2, 2), (3, 4)):
        return tuple(m)


def cases():
    data = T["CONFIRMED"]
    raw = decompress((HERE.parent / "confirmed_all.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == data
    cases = {(u, h): p for rev, u, h, p, *_ in json.loads(raw) if not rev}
    assert len(cases) == 312
    return cases


PLAN = "6ab3caea2b784513af1a9fe35721942c7f7a904bd88d6061a8b293fea29062f8"


def selection():
    # Use a representative of every distinct pair of paths on the other 477.
    representatives = {}
    for h, p in sorted(paths.items()):
        if p.count(4720) >= 6:
            continue
        key = tuple(tuple(w) for w in R["arms"](p, A, 1))
        representatives.setdefault(key, h)
    for h in representatives.values():
        yield None, h, 1
    for (u, h), p in sorted(cases().items()):
        if group(p):
            for j in (1, 4):
                yield u, h, j


def collect():
    sys.path.insert(0, str(LAB["LAW"]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    trials = []
    for rev in (False, True):
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        joint = {732: 8192, 2124: 8192}
        base = reserve(Settlement(op).advance(), joint)
        advance_reserved(base, joint)
        assert base.settled and not base.remaining
        assert all(
            base.stock[u] == 1
            and base.credit[u] == sum(book[u][3:])
            and list(base.sent[u]) == book[u][:3]
            for u in links
        )
        last = None
        ready = base
        for u, h, j in selection():
            if last != u:
                ready = reserve(base, [u])
                advance_reserved(ready, [u])
                assert ready.settled and not ready.remaining
                last = u
            pos = int(ready.credit[A] + ready.debit[A])
            lab = reserve(ready, [h, A])
            advance_reserved(lab, [h], limit=0)
            while lab.credit[A] - ready.credit[A] < j:
                assert not lab.settled
                advance_reserved(lab, limit=1)
            cut = 2 * j - 1
            assert lab.credit[A] + lab.debit[A] == pos + cut
            advance_reserved(lab, [A])
            assert (
                lab.settled
                and not lab.remaining
                and lab.funding_log[A, pos + cut] == (1,)
            )
            word = lab.words(A)[pos:].tobytes()
            trials.append([rev, u, h, j, word.hex()])
            if len(trials) % 100 == 0:
                print("Signed readings", len(trials), flush=True)
    return trials


DIGEST = "404908801fbbe9f6678070ce1555c07db95dd9795e6985a2ea22b19e6a028d9a"


def measured(word, rev, j):
    slots = sorted(links[A], reverse=rev)
    w = bytes.fromhex(word)
    i = 2 * j - 1
    assert all(248 <= x <= 253 for x in w)
    assert w[i] < 251 and w[i + 1] < 251 and w[i + 2] >= 251
    stop = next(k for k in range(i + 2, len(w)) if w[k] < 251)
    assert 1 <= stop - (i + 2) <= 2
    return any(slots[x - 251] == 4947 for x in w[i + 2 : stop])


def bit(h, initial, rev, j):
    w = dict(R["replay"](links, initial, h, A, 2 * j - 1, j, 0, 0, rev))[A]
    return measured(w, rev, j), w


def reference(rev):
    signed = {}
    before = {}
    for flip, v, j, h, d, k, words in R["archive"]("returns.json.gz", R["RAW"]):
        if flip != rev or v != A or d or not group(paths[h]):
            continue
        word = dict(words)[A]
        assert bit(h, start, rev, j)[1] == word
        yes = measured(word, rev, j)
        assert yes == (j == 1 or group(paths[h])[1] != 4)
        if j == 1:
            before[h] = word
        else:
            signed[h] = word
    assert len(before) == len(signed) == 17
    pairs = []
    patterns = Counter()
    for h, k in combinations(sorted(signed), 2):
        a, b = [bytes.fromhex(signed[z]) for z in (h, k)]
        if sorted(a) != sorted(b):
            continue
        if measured(signed[h], rev, 4) != measured(signed[k], rev, 4):
            differences = [i for i, (x, y) in enumerate(zip(a, b), 1) if x != y]
            if (h, k) == (3142, 5636):
                assert differences == [10, 12]
            patterns[tuple(differences)] += 1
            pairs.append((h, k))
    assert (3142, 5636) in pairs
    print("Pairs with opposite outcomes at fixed counts", len(pairs), patterns)
    assert patterns == Counter({(10, 12): 23, (10, 12, 14, 16, 18): 6})
    return len(pairs)


def transfer(rev):
    words = {}
    old = Counter()
    scores = Counter()
    touched = Counter()
    added = cases()
    for h, p in paths.items():
        if p.count(4720) >= 6:
            continue
        yes, word = bit(h, start, rev, 1)
        words[None, h, 1] = word
        old[R["disjoint"](*R["arms"](p, A, 1)), yes] += 1
    for (u, h), p in added.items():
        primer, change = T["path"](u, start)
        initial = start | change
        m = group(p)
        assert p == T["path"](h, initial)[0]
        if m:
            touched[(primer[1:].count(A), m)] += 1
        for j in (1, 4):
            yes, word = bit(h, initial, rev, j)
            words[u, h, j] = word
            scores[m, j, yes] += 1
            if m:
                assert yes == (j == 1 or m[1] != 4)
    assert old == Counter({(True, True): 324, (False, True): 146, (False, False): 7})
    for m, n in [((1, 1), 36), ((2, 2), 40), ((3, 4), 72)]:
        assert scores[m, 1, True] == scores[m, 4, m != (3, 4)] == n
    assert (
        scores[None, 4, False] == 164
        and scores[None, 1, False] == 80
        and scores[None, 1, True] == 84
    )
    assert sum(touched.values()) == 148
    assert sum(n for (c, _), n in touched.items() if c == 3) == 112
    assert sum(n for (c, _), n in touched.items() if c == 0) == 36
    print("Extra", rev, old, "transferred", scores)
    return words


def check():
    records = R["archive"]("bit.json.gz", DIGEST)
    for rev in (False, True):
        reference(rev)
        words = transfer(rev)
        count = 0
        for u, h, j in selection():
            assert next(records) == [rev, u, h, j, words[u, h, j]]
            count += 1
        assert count == 304
    assert next(records, None) is None
    print("Native words matched", 2 * count)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. --record only writes a missing archive.")
    assert sha256((HERE / "BIT_PLAN.md").read_bytes()).hexdigest() == PLAN
    dest = HERE / "bit.json.gz"
    if sys.argv[1:]:
        data = json.dumps(collect(), separators=(",", ":")).encode()
        print(len(data), sha256(data).hexdigest())
        if sys.argv[1] == "--record":
            with dest.open("xb") as f:
                f.write(compress(data, mtime=0))
        assert decompress(dest.read_bytes()) == data
    else:
        check()
