"""Check both journals of each payment and recover signed totals using fresh and old records."""

from collections import Counter, defaultdict
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
meter = run_path(str(HERE / "meter.py"))
p = meter["p"]
Q, X, panel = (p[k] for k in ("Q", "X", "panel"))
light = run_path(str(HERE.parents[1] / "light/read.py"))
C, W = light["chart"], light["OPT"]["working"]
guide = light["GUIDE"]


@cache
def incoming(u, reverse):
    return tuple(sorted((j for j in C(u) if W(j)), reverse=reverse))


def start(mode, launch):
    reverse = mode == "opposite"
    if mode == "empty":
        route = []
    elif mode == "local":
        route = guide[-2:]
    else:
        route = light["incident"](-1 if reverse else 1, 0, "shot")[:-4]
        assert len(route) - 1 == (5167 if reverse else 5165)
        assert route[-len(guide) :] == guide
    assert not (set(guide[:-1]) & panel)
    assert len(route) == len(set(route))
    log = defaultdict(bytearray)
    for u, v in zip(route, route[1:]):
        log[u].append(C(u).index(v))
        log[v].append(3 + incoming(v, reverse).index(u))
    assert launch == {str(u): b.hex() for u, b in log.items()}
    assert not route or route[-1] == X
    # Only the local guide and the detector can be reached after this cut.
    # Fail if a subsequent payment touches the distant source fixture.
    occupied = p["residents"] | set(guide[:-1])
    hand = p["opening"]()
    for u, v in zip(guide, guide[1:]):
        hand[u] = (C(u).index(v) + int(u in log)) % 3
    if route:
        occupied.add(X)
    lane = 1 - route[-2] % 2 if route else 0
    return occupied, hand, lane


distant = set(map(int, light["OLD"]["rosters"])) | set(guide[:-100])


def replay(base, grants, entries, reverse, limit=None):
    occupied, h, lane = base
    stock = Counter(occupied)
    stock.update(grants)
    hand = h.copy()
    sent = Counter()
    loss = Counter()
    logs = defaultdict(bytearray)
    active = {u for u in grants if stock[u] > 1}
    visits = idle = 0
    while idle < 2 and visits != limit:
        due = sorted(u for u in active if u % 2 == lane)
        delivered = defaultdict(list)
        for u in due:
            assert u not in distant
            for _ in range(min(stock[u] - 1, 3)):
                k = hand.get(u, 0)
                v = C(u)[k]
                assert v not in distant
                stock[u] -= 1
                hand[u] = (k + 1) % 3
                logs[u].append(k)
                sent[u] += 1
                if W(v):
                    delivered[v].append(3 + incoming(v, reverse).index(u))
                else:
                    loss[v] += 1
            if stock[u] <= 1:
                active.remove(u)
        for v, credits in delivered.items():
            logs[v].extend(sorted(credits))
            stock[v] += len(credits)
            if stock[v] > 1:
                active.add(v)
        idle = 0 if due else idle + 1
        visits += 1
        lane = 1 - lane
    assert entries == {str(u): b.hex() for u, b in logs.items()}
    if limit is None:
        assert not active and set(stock.values()) == {1}
    return (set(stock), {u: j for u, j in hand.items() if j}, lane), sent, loss


def cover():
    groups = [frozenset(u for u in C(v) if u in Q) for v in p["neutral"]]

    @cache
    def smallest(left):
        if not left:
            return 0
        k = min(left)
        return 1 + min(smallest(left - g) for g in groups if k in g)

    assert smallest(frozenset(Q)) == len(meter["listeners"]) == 16


def check(data, mode):
    reverse = mode == "opposite"
    start_cut = start(mode, data["launch"])
    rows = data["rows"]
    assert rows.keys() == p["menus"]().keys()
    first = meter["directions"](rows["blank"][1])
    assert first == {u: start_cut[1].get(u, 0) for u in panel}
    result = {}
    for name, funds in p["menus"]().items():
        old, survey, probe = rows[name]
        final, sent, loss = replay(start_cut, funds, old, reverse)
        replay(final, dict.fromkeys(panel, 2), survey, reverse, 2)
        replay(final, {X: 1}, probe, reverse)
        fresh = meter["directions"](survey)
        assert fresh == {u: final[1].get(u, 0) for u in panel}
        memory = {u: old.get(str(u), "") for u in meter["listeners"]}
        residue, integer = meter["read"](first, fresh, memory, reverse)
        assert (
            integer == sum(Q.get(u, 0) * n for u, n in funds.items())
            and residue == integer % 3
        )
        result[name] = (integer, final, sent, loss)
    assert [result[k][0] for k in ("blank", "positive", "negative")] == [0, 1, -1]
    assert (
        len(
            {
                tuple(sorted(rows[k][1].items()))
                for k in ("blank", "positive", "negative")
            }
        )
        == 3
    )
    expected = {
        "opposite": (45, -42),
        "equal": (6, -18),
        "odd": (3, 0),
        "three": (2, -1),
    }
    for key, z in p["turns"].items():
        left, right = (key + "/" + i for i in ("left", "right"))
        a, cut, left_issues, dl = result[left]
        b, other, right_issues, dr = result[right]
        assert (a, b) == expected[key] and cut == other
        assert rows[left][0] != rows[right][0] and rows[left][1:] == rows[right][1:]
        assert {
            u: left_issues[u] - right_issues[u]
            for u in left_issues.keys() | right_issues.keys()
            if left_issues[u] != right_issues[u]
        } == {u: 3 * n for u, n in z.items()}
        sinks = {32677315, 33358365, 33360935}
        if key == "equal":
            assert dl == dr
        else:
            assert dl == dr + Counter(sinks)
        if mode == "pulse":
            left_count, right_count, delta, m, n = {
                "opposite": (45, 42, 3, 14, -15),
                "equal": (26, 26, 3, 1, -7),
                "odd": (51, 48, -6, 3, 2),
                "three": (94, 91, 2, 0, -1),
            }[key]
            for k, count, correction in [
                (left, left_count, m),
                (right, right_count, n),
            ]:
                assert sum(p["menus"]()[k].values()) == count
                assert (
                    meter["difference"](first, meter["directions"](rows[k][1])) == delta
                )
                earlier = {v: rows[k][0].get(str(v), "") for v in meter["listeners"]}
                assert (
                    sum(meter["corrections"](earlier, reverse).values()) == correction
                )
            if key == "three":
                assert rows[left][0][str(X)].startswith("0302")
                assert rows[right][0][str(X)].startswith("0305")
                assert rows[left][1][str(X)] == "01020305"
                assert rows[left][2][str(X)] == "010502"
            print(
                key,
                (a, b),
                "payments",
                left_issues.total(),
                right_issues.total(),
                "lost",
                dl.total(),
                dr.total(),
                "X credits",
                *(
                    sum(w >= 3 for w in bytes.fromhex(rows[k][0].get(str(X), "")))
                    for k in (left, right)
                ),
            )


def main():
    cover()
    assert {u for u in panel if u not in Q} == p["neutral"]
    for u in panel:
        assert C(u) == p["C"](u)
        assert all(W(v) == p["W"](v) for v in C(u))
    assert p["residents"] >= Q.keys()
    for name, z in p["turns"].items():
        assert z.keys() <= p["residents"]
        y = p["difference"](z)
        if name == "odd":
            odd = {u: n for u, n in y.items() if n % 2}
            assert odd == {32676932: 3, 33358340: 3, 33360932: 3}
            assert Counter(y.values()) == {3: 3, 2: 21, -2: 24}
        else:
            assert y.keys() <= Q.keys()
    books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(books) == {"pulse", "opposite", "empty", "local"}
    for mode, b in books.items():
        check(b, mode)
    print(
        "Fresh records match within every pair. Sixteen neutral notebooks resolve all 44 integer readings."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
