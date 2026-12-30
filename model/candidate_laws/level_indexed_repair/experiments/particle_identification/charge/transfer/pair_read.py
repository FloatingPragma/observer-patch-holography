"""Identify the signed account from payments, then check the independent task prices."""

from collections import Counter, defaultdict
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
geom = run_path(str(HERE / "pair_guides.py"))
check = run_path(str(HERE / "check.py"))
q, shifts = check["calibrate"](check["book"](HERE.parent / "books.json.gz"))
DIGEST = "bf5b599485c2762e164d92aec347561fc89ad6a2a681de083b32ba8f4c49e552"


def archive():
    raw = gzip.decompress(geom["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def inspect(row, roster, core, arc, mid, name):
    w, a, b, c, i, j, k, t, d, f = core
    stock = Counter(set(core + arc) - {c, arc[mid]})
    if name == "gap":
        stock[j] = 0
    traffic, credits = Counter(), Counter()
    cold = check["panel"](row["cold"], roster, traffic, credits)
    assert set(cold) == {w, a, c, t}
    for u, v in ((w, a), (a, w), (c, w), (t, d)):
        n, side = cold[u]
        assert n == stock[u] and roster[str(u)][0][side] == v
    grants = dict(blank=[], one=[w], pair=[w, w], split=[w, c], neutral=[c, c], gap=[w, w])
    assert row["grants"] == grants[name]
    stock.update(grants[name])
    signed = Counter({u: n * q.get(u, 0) for u, n in Counter(grants[name]).items()})
    initial = sum(signed.values()) % 3
    logs, history = defaultdict(list), {}

    def inspect_cut(challenges):
        prices = check["panel"](challenges, roster, traffic, credits)
        assert prices.keys() == cold.keys()
        for u, (n, side) in prices.items():
            n0, h0 = cold[u]
            issues = sum(v < 3 for v in logs.get(u, ()))
            assert n == stock[u] and side == (h0 + issues) % 3
            offset = shifts.get(u, (0, 0, 0))
            value = (n - n0) * q.get(u, 0) + offset[side] - offset[h0]
            assert (value - signed[u]) % 3 == 0
        assert sum(signed.values()) % 3 == initial
        free = {u: n - 1 for u, n in stock.items() if n > 1}
        history[sum(traffic.values())] = check["sparse"](signed), free

    inspect_cut(row["admission"])
    through_t = None
    for cut in row["cuts"]:
        sent, got = Counter(), Counter()
        for u, words in cut["entries"].items():
            doors, priority = roster[u]
            h = int(u)
            for s in bytes.fromhex(words):
                assert s < 6
                if s < 3:
                    if logs[h]:
                        previous = next((p for p in reversed(logs[h]) if p < 3), None)
                        assert previous is None or s == (previous + 1) % 3
                    sent[h, doors[s]] += 1
                else:
                    got[priority[s - 3], h] += 1
                    credits[h] += 1
                logs[h].append(s)
        assert sent and sent == got
        assert Counter(u for u, _ in sent.elements()) == history[sum(traffic.values())][1]
        for (u, v), n in sent.items():
            assert n == 1
            stock[u] -= 1
            stock[v] += 1
            signed[u] -= q.get(v, 0)
            signed[v] += q.get(v, 0)
        traffic.update(sent)
        inspect_cut(cut["panel"])
        if (a, t) in sent:
            assert through_t is None
            through_t = {u: tuple(words) for u, words in logs.items() if u not in (w, c)}
    assert not history[sum(traffic.values())][1]
    return history, dict(logs), through_t


def arrival(words, priority):
    """Just one receiving observer's compact journal, on one opening."""
    assert len(words) == 1 and 3 <= words[0] < 6
    return priority[words[0] - 3]


def score(settings, roster, core, arc, mid):
    w, a, _, c, _, _, _, t, _, _ = core
    assert set(settings) == set(geom["SETTINGS"])
    runs = {name: inspect(row, roster, core, arc, mid, name) for name, row in settings.items()}
    s = q[t]
    assert (q[w] + s) % 3 == 0
    main = runs["pair"][0]
    assert main[0] == ({w: s}, {w: 2})
    assert main[8] == ({a: s}, {a: 1})
    assert main[9] == ({t: s}, {t: 1})
    assert runs["gap"][0][6] == ({a: s}, {})
    assert runs["one"][0][8] == runs["split"][0][8] == ({w: s, t: s}, {t: 1})
    assert runs["neutral"][0][9] == ({w: s, c: s, t: s}, {t: 1})
    assert runs["blank"][1] == {} and t not in runs["gap"][1]
    assert all(runs[n][2] == runs["pair"][2] for n in ("one", "split", "neutral"))
    first = runs["pair"][2]
    assert [op < 3 for op in first[a]] == [False, True, False, True]
    assert arrival(first[t], roster[str(t)][1]) == a
    r = arc[mid]
    for name in ("pair", "split", "neutral"):
        v = arrival(runs[name][1][r], roster[str(r)][1])
        assert v == arc[mid - 1 if name == "pair" else mid + 1]
    for name in ("gap", "one", "blank"):
        assert r not in runs[name][1]
    exterior = [{u: words for u, words in runs[n][1].items() if u not in (w, c)}
                for n in ("split", "neutral")]
    assert exterior[0] == exterior[1]


def check_roster(roster, rev):
    for u, (doors, payers) in roster.items():
        assert tuple(doors) == geom["near"](int(u))
        working = [v for v in doors if not geom["grid"]["drains"](202, v)]
        assert payers == sorted(working, reverse=bool(rev))


def audit(data):
    guides = list(geom["guides"](q))
    cases = data["trials"]
    assert len(data["rosters"]) == 2 and len(cases) == 4 * len(guides)
    counts = Counter()
    for rev, roster in enumerate(data["rosters"]):
        check_roster(roster, rev)
        for core, arc in guides:
            w = core[0]
            for mid in (5, 6):
                score(cases[f"{w}/{rev}/{mid}"], roster, core, arc, mid)
                counts[q[w]] += 1
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(audit(archive()))
