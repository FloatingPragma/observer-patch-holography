"""Recheck broad A/C candidate intervals through the last available receipt."""

from collections import Counter
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
ROT = HERE.parent
A = run_path(str(ROT / "check_follow.py"))
B = A["B"]
T = A["T"]
SOURCE = B["F"]["PRIOR"]
LOAD = B["Z"]["load"]


def news(prefix, roster, sink):
    C = B["Z"]["C"]
    ps = C["joined"](prefix, [])
    _, back, _ = C["past"](ps, roster, sink)
    edges = {}
    for u, word in ps.items():
        for i in range(1, len(word) + 1):
            e = u, i
            edges[e] = [(u, i - 1)] if i > 1 else []
            if e in back:
                edges[e].append(back[e])
    f, n = {}, 0
    for e in TopologicalSorter(edges).static_order():
        f[e] = max((f[k] for k in edges[e]), default=0)
        if e[0] == 8 and e in back:
            n += 1
            f[e] = n
    assert n == 54
    return {u: f[u, len(w)] for u, w in ps.items()}


def tagged(p, before):
    last = before.copy()
    seq = {h: [] for h in B["READERS"]}
    for u, v in zip(p, p[1:]):
        last[v] = max(last.get(u, 0), last.get(v, 0))
        if v == 8:
            last[v] += 1
        if v in seq:
            seq[v].append(last[v])
    return last, seq


def cases():
    prefixes = LOAD("gateway_prefix.json.gz", B["PREFIX"])
    menus = LOAD("rotation/launches.json.gz", B["BROAD"])
    panels = SOURCE["load"]("books.json.gz", SOURCE["DIGEST"])
    native = LOAD("rotation/reporters.json.gz", A["REPORTS"])
    _, donors = A["A"]["menu"]()
    for label in B["LABELS"][:2]:
        source = panels[label]
        sink = source["sink"]
        roster = {int(k): v for k, v in source["roster"].items()}
        before = news(prefixes[label], roster, sink)
        baseline = menus[label][3]
        jobs = [((), [], {str(k): baseline[str(k)] for k in donors})]
        if label == A["LABEL"]:
            for name, code, base in [
                ("follow", A["DIGEST"], ()),
                ("double", A["DOUBLE"], (7,)),
                ("hold", A["HOLD"], (166,)),
            ]:
                more, *rest, rows = LOAD("rotation/" + name + ".json.gz", code)
                for k, v in more.items():
                    assert roster.setdefault(int(k), v) == v
                for h, (prep, shots) in rows.items():
                    if shots:
                        jobs.append((base + (int(h),), rest + [prep], shots))
        for setup, preparations, shots in jobs:
            start = before
            for h, w in zip(setup, preparations, strict=True):
                assert not A["QUIET"] & w.keys()
                path = A["contacts"](w, roster, h, sink)
                start, _ = tagged(path, start)
            for u, (w, m) in shots.items():
                key = setup + (int(u),)
                path = A["contacts"](w, roster, int(u), sink)
                _, tags = tagged(path, start)
                assert m == tags[65]
                check = native[label].get(",".join(map(str, key)))
                if check is not None:
                    assert w == check[1]
                    for i, h in enumerate(B["READERS"]):
                        assert tags[h] == check[2][6 * i + 1]
                yield label, key, w, path, tags


def assess(filename, limit, small=False):
    data = json.loads((HERE / filename).read_text())
    import gzip
    from hashlib import sha256

    raw = gzip.decompress((HERE / "full.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "7874c537a741c26eac0beb1f1313979a9a7648756f45c6e528ca331702bb6a50"
    )
    full = json.loads(raw)
    table = {(a, b, c): n for a, b, c, n in data["wait"]}
    assert all(type(n) is int for n in table.values())
    assert 0 < min(table.values()) and max(table.values()) == limit
    needed = {tuple(v) for _, _, _, a, b, _ in data["coeff"] for v in [a, b]}
    proof = {}
    outcomes = {}
    count, steps = 0, 0
    tested = Counter()
    for label, key, words, path, tags in cases():
        if small and (label != A["LABEL"] or len(key) > 1):
            break
        if small:
            assert (
                ",".join(map(str, key))
                in LOAD("rotation/reporters.json.gz", A["REPORTS"])[label]
            )
        count += 1
        if key in needed and label == A["LABEL"]:
            proof[key] = (words, path, tags)
        for h, ii in B["indices"](path).items():
            gaps = [tuple(path[x - 1 : y + 1]) for x, y in zip(ii, ii[1:])]
            vals = tuple(T["duration"](w, table) for w in gaps)
            assert len(ii) == len(tags[h])
            assert all(
                op >= 3 if j % 2 == 0 else op < 3
                for j, op in enumerate(bytes.fromhex(words[str(h)]))
            )
            assert h not in key and h != 8
            for size in range(3, len(ii) + 1):
                sig = (
                    h,
                    words[str(h)][: 4 * size - 2],
                    tuple(v if small else max(54, v) for v in tags[h][:size]),
                )
                assert outcomes.setdefault(sig, vals[: size - 1]) == vals[: size - 1]
                tested[h, size] += 1
            steps += len(gaps)
    assert count == (33 if small else 11517)
    assert steps == (226 if small else 81530)
    assert len(outcomes) == (18 if small else 23)
    net = Counter()
    for h, size, pos, a, b, n in data["coeff"]:

        def rec(key):
            words, path, tags = proof[tuple(key)]
            ii = B["indices"](path)[h][:size]
            sig = words[str(h)][: 4 * size - 2], tags[h][:size]
            entries = full[",".join(map(str, (h, *key)))]
            target = {3: 94, 21: 37, 65: 42}[h] + size
            book = B["through"](entries, target)
            observed = [
                e["latestForeignCredit"] for e in book if e["kind"] == "credit"
            ][-size:]
            assert observed == sig[1]
            return (sig, book), [tuple(path[x - 1 : y + 1]) for x, y in zip(ii, ii[1:])]

        left, x = rec(a)
        right, y = rec(b)
        assert type(n) is int and n != 0 and left == right
        assert x[pos] != y[pos] and any(p == q for p, q in zip(x, y, strict=True))
        for w, m in [(x[pos], n), (y[pos], -n)]:
            for turn in T["turns"](w):
                net[turn] += m
    flights = Counter()
    for (_, i, j), n in net.items():
        flights[i, j] += n
    assert +net == {(3, 10, 3): 1} and (-net).total() == limit + 1
    assert not +flights and (-flights).total() == limit
    print(count, steps, len(outcomes), tested)
    print(f"3→10→3 needs at least {limit} shortest flights.")


def check():
    assess("small5.json", 88, True)
    assess("proof.json", 164)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
