"""Compare four receipt gaps to both purchased answers. See TRANSFER_PLAN.md."""

from collections import Counter, defaultdict, deque
from gzip import decompress
import json
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "three_clocks.py"))
R = T["READ"]
B = R["B"]
INITIAL = R["initial"]
LINKS = R["links"]
SINK = R["sink"]
PLAN = "991a072b43b23e82ceb271f45b2fcf3939d235aaa6609995895891cc1c241f46"


def path(h, start):
    p = []
    doors = {}
    while h != SINK:
        p.append(h)
        i = doors.get(h, start[h])
        doors[h] = (i + 1) % 3
        h = LINKS[h][i]
    return p, doors


def gaps(p):
    where = [i for i, u in enumerate(p) if u == B]
    if len(where) >= 6:
        v = tuple(b - a for a, b in zip(where[:4], where[1:5]))
        assert all(x % 2 == 0 for x in v)
        return tuple(x // 2 for x in v)


def original():
    paths = run_path(str(R["SHELLS"] / "first_response.py"))["inputs"]()[4]
    return {h: gaps(p) for h, p in sorted(paths.items()) if p.count(B) >= 6}


def selected():
    old = original()
    assert len(old) == 43
    # An unchanged prefix through receipt five leaves all four gaps
    # unchanged, even if eligibility later disappears.
    support = set()
    for h in old:
        p, _ = path(h, INITIAL)
        assert gaps(p) == old[h]
        support.update(p[: [i for i, v in enumerate(p) if v == B][4]])
    tested = set()
    picked = []
    for u in sorted(LINKS):
        if u == B:
            continue
        _, update = path(u, INITIAL)
        if update.get(B, INITIAL[B]) != INITIAL[B]:
            continue
        if not any(u in support and v != INITIAL[u] for u, v in update.items()):
            continue
        start = INITIAL | update
        v = {h: gaps(path(h, start)[0]) for h in old}
        changed = {h: t for h, t in v.items() if t and t != old[h]}
        key = tuple(v.values())
        if changed and key not in tested:
            picked.append((u, changed))
            tested.add(key)
            if len(picked) == 12:
                break
    return picked


def predicted(t, rev):
    a, b, c, d = t
    return str(int(c * c > 5 * b * d)) + str(
        int(9 * a > 5 * b or (rev and 9 * a == 5 * b))
    )


def linear(t):
    return "".join(str(int(T["dot"](w, t) > 0)) for w in T["TESTS"])


CONFIRMED = "9ad550ad08e0f1315c8e2e6187fec26e2ae86190c37021a8751b8366e73b4e31"


def race(p, j, rev):
    # Compare a release after receipt j, targeting the k-th return.
    k = 2 if j == 2 else 1
    visits = [i for i, u in enumerate(p) if u == B]
    a, b = visits[j - 1], visits[j + k]
    route = p[a : b + 1]
    doors = defaultdict(deque)
    for u, v in zip(route, route[1:]):
        doors[u].append(v)
    current = [B, B]
    returns = []
    simultaneous = False
    while True:
        following = []
        arrivals = []
        for u in current:
            v = doors[u].popleft()
            if v == B:
                arrivals.append(u)
            else:
                following.append(v)
        if len(arrivals) == 2:
            simultaneous = True
        returns += sorted(arrivals, reverse=rev)
        if len(returns) >= k:
            return returns[k - 1], simultaneous
        current = following + [B] * len(arrivals)


def read_word(hexword, rev, n):
    # Native signed entries store the payer slot in local priority order.
    word = bytes.fromhex(hexword)
    assert all(248 <= x <= 253 for x in word)
    slots = R["slots"][B][::-1] if rev else R["slots"][B]
    return [slots[x - 251] for x in word if x >= 251][n - 1]


def purchase(paths, rev, native):
    result = {}
    ties = Counter()
    raw = {}
    for h, p in paths.items():
        payers = []
        for j in (2, 4):
            who, tie = race(p, j, rev)
            ties[j] += int(tie)
            payers.append(who)
        assert payers == native[h], (h, rev, payers, native[h])
        raw[h] = tuple(payers)
        result[h] = str(int(payers[0] == 4505)) + str(int(payers[1] == 4941))
    return result, ties, raw


def test_anchor(old, rev, trials):
    paths = run_path(str(R["SHELLS"] / "first_response.py"))["inputs"]()[4]
    full = {h: paths[h] for h in old}
    native = {
        (h, j): read_word(dict(suffix)[B], rev, 4 if j == 2 else 5)
        for h, j, n, _, suffix in trials
        if j in (2, 4) and n == 1
    }
    ans, ties, raw = purchase(full, rev, {h: [native[h, 2], native[h, 4]] for h in old})
    assert (
        ans == T["paid"](trials, rev) == {h: predicted(t, rev) for h, t in old.items()}
    )
    assert ties[2] == ties[4] == 1
    assert race(full[5401], 4, rev) == (4941 if rev else 4505, True)
    return full, ans, raw


def check():
    assert sha256((HERE / "TRANSFER_PLAN.md").read_bytes()).hexdigest() == PLAN
    content = decompress((HERE / "confirmed_all.json.gz").read_bytes())
    assert sha256(content).hexdigest() == CONFIRMED
    rows = iter(json.loads(content))
    old = original()
    new = selected()
    print("Changed four-gap readings by primer", [(u, len(v)) for u, v in new])
    all_answers = {}
    for rev, trials in R["data"]("paid_return.json.gz", R["W"]["DIGEST"]):
        original_paths, actual, raw = test_anchor(old, rev, trials)
        scores = Counter()
        seen = {t: actual[h] for h, t in old.items()}
        ties = Counter()
        all_answers[rev] = {}
        baseline = Counter()
        for u, changed in new:
            primer, change = path(u, INITIAL)
            start = INITIAL | change
            routes = {}
            records = {}
            for h, t in changed.items():
                flip, first, source, p, early, late = next(rows)
                assert (flip, first, source) == (rev, u, h)
                assert p == path(h, start)[0] and gaps(p) == t
                routes[h] = p
                records[h] = [read_word(early, rev, 4), read_word(late, rev, 5)]
            readings, count, payers = purchase(routes, rev, records)
            ties.update(count)
            for h, t in changed.items():
                answer = readings[h]
                baseline[answer] += 1
                all_answers[rev][u, h] = answer
                pred = predicted(t, rev)
                scores.update(
                    {
                        "cases": 1,
                        "E": answer[0] == pred[0],
                        "L": answer[1] == pred[1],
                        "both": answer == pred,
                        "earlier": answer == linear(t),
                        "new": t not in seen,
                    }
                )
                if t not in seen:
                    scores["new matched"] += answer == pred
                assert seen.setdefault(t, answer) == answer
            if u == 3325:
                assert changed[3323][:2] == changed[3508][:2] == (11, 21)
                assert (readings[3323], readings[3508]) == ("10", "01")
            if u in (754, 2323):
                p = original_paths[5401]
                assert old[5401] == (5, 9, 16, 19) and changed[5401] == (5, 9, 16, 17)
                assert (
                    p[69] == B
                    and p[:70].count(B) == 4
                    and set(primer).isdisjoint(p[:70])
                )
                assert (
                    routes[5401][:84] == p[:84]
                    and p[83] == 3892
                    and p[84] != routes[5401][84]
                )
                assert race(routes[5401], 4, rev) == (4505, False)
                if rev:
                    assert raw[5401][1] == 4941 and payers[5401][1] == 4505
        assert scores == Counter(
            {
                "cases": 312,
                "E": 304,
                "L": 286 if rev else 288,
                "both": 278 if rev else 280,
                "earlier": 290,
                "new": 237,
                "new matched": 213 if rev else 214,
            }
        )
        assert baseline == Counter({"01": 188, "10": 60, "00": 50, "11": 14})
        assert ties == Counter({2: 4, 4: 0})
        print("Reversed priority", rev, scores, "actual", baseline, "ties", ties)
    assert next(rows, None) is None
    print(
        "Pairs changed by priority",
        sum(t != all_answers[True][k] for k, t in all_answers[False].items()),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
